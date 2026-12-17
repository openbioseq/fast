//! Interactive Ratatui frontend for `fast hist`.

use std::io;
use std::path::Path;

use ratatui::DefaultTerminal;
use ratatui::Frame;
use ratatui::crossterm::event::{self, Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use ratatui::layout::{Alignment, Constraint, Layout, Rect};
use ratatui::style::{Color, Modifier, Style};
use ratatui::text::{Line, Span};
use ratatui::widgets::{Bar, BarChart, BarGroup, Block, List, ListItem, ListState, Paragraph};
use unicode_width::{UnicodeWidthChar, UnicodeWidthStr};

use crate::hist::{self, Histogram, LengthRange};
use crate::report::FileReport;

const ACCENT: Color = Color::Cyan;
const MUTED: Color = Color::DarkGray;
const ERROR: Color = Color::Red;
const BAR_COLORS: [Color; 6] = [
    Color::Cyan,
    Color::Yellow,
    Color::Green,
    Color::Red,
    Color::Magenta,
    Color::Blue,
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum InputField {
    Bin,
    Length,
    MinReads,
    ShowSkipped,
}

impl InputField {
    fn next(self) -> Self {
        match self {
            Self::Bin => Self::Length,
            Self::Length => Self::MinReads,
            Self::MinReads => Self::ShowSkipped,
            Self::ShowSkipped => Self::Bin,
        }
    }

    fn previous(self) -> Self {
        match self {
            Self::Bin => Self::ShowSkipped,
            Self::Length => Self::Bin,
            Self::MinReads => Self::Length,
            Self::ShowSkipped => Self::MinReads,
        }
    }
}

#[derive(Clone, Debug)]
struct Message {
    text: String,
    error: bool,
}

pub struct HistTui {
    files: Vec<FileReport>,
    selected: usize,
    bin_input: String,
    bin_length: u64,
    length_input: String,
    length_range: Option<LengthRange>,
    min_reads_input: String,
    min_reads: u64,
    show_skipped: bool,
    included_counts: Vec<Option<u64>>,
    focus: InputField,
    replace_on_type: bool,
    message: Option<Message>,
    histogram: Option<Histogram>,
}

impl HistTui {
    pub fn new(
        files: Vec<FileReport>,
        bin_length: u64,
        length_range: Option<LengthRange>,
        min_reads: u64,
    ) -> Self {
        let bin_length = bin_length.max(1);
        let mut app = Self {
            files,
            selected: 0,
            bin_input: bin_length.to_string(),
            bin_length,
            length_input: length_range
                .map(LengthRange::input_text)
                .unwrap_or_default(),
            length_range,
            min_reads_input: min_reads.to_string(),
            min_reads,
            show_skipped: true,
            included_counts: Vec::new(),
            focus: InputField::Bin,
            replace_on_type: true,
            message: None,
            histogram: None,
        };
        app.recompute_included_counts();
        app.refresh();
        app
    }

    pub fn run(
        files: Vec<FileReport>,
        bin_length: u64,
        length_range: Option<LengthRange>,
        min_reads: u64,
    ) -> io::Result<()> {
        let mut app = Self::new(files, bin_length, length_range, min_reads);
        let mut terminal = ratatui::try_init()?;
        let run_result = app.event_loop(&mut terminal);
        let restore_result = ratatui::try_restore();
        run_result?;
        restore_result
    }

    fn event_loop(&mut self, terminal: &mut DefaultTerminal) -> io::Result<()> {
        loop {
            terminal.draw(|frame| self.render(frame))?;
            match event::read()? {
                Event::Key(key)
                    if matches!(key.kind, KeyEventKind::Press | KeyEventKind::Repeat) =>
                {
                    if self.handle_key(key) {
                        return Ok(());
                    }
                }
                _ => {}
            }
        }
    }

    fn handle_key(&mut self, key: KeyEvent) -> bool {
        let control = key.modifiers.contains(KeyModifiers::CONTROL);
        if control && matches!(key.code, KeyCode::Char('c' | 'C')) {
            return true;
        }

        match key.code {
            KeyCode::Char('q' | 'Q') | KeyCode::Esc => true,
            KeyCode::Enter if self.focus == InputField::ShowSkipped => {
                self.toggle_show_skipped();
                false
            }
            KeyCode::Tab | KeyCode::Enter => {
                self.normalize_active_input();
                self.focus = self.focus.next();
                self.replace_on_type = true;
                false
            }
            KeyCode::BackTab => {
                self.normalize_active_input();
                self.focus = self.focus.previous();
                self.replace_on_type = true;
                false
            }
            KeyCode::Up | KeyCode::Left => {
                self.select_relative(-1);
                false
            }
            KeyCode::Down | KeyCode::Right => {
                self.select_relative(1);
                false
            }
            KeyCode::Char('[') => {
                self.select_relative(-1);
                false
            }
            KeyCode::Char(']') => {
                self.select_relative(1);
                false
            }
            KeyCode::Char(' ') if self.focus == InputField::ShowSkipped => {
                self.toggle_show_skipped();
                false
            }
            KeyCode::Backspace => {
                if self.focus != InputField::ShowSkipped {
                    self.replace_on_type = false;
                    if let Some(input) = self.active_input_mut() {
                        input.pop();
                    }
                    self.apply_active_input();
                }
                false
            }
            KeyCode::Delete => {
                self.clear_active_input();
                false
            }
            KeyCode::Char('c' | 'C') if !control => {
                self.clear_active_input();
                false
            }
            KeyCode::Char(ch) if !control => {
                if self.accepts_char(ch) {
                    self.type_char(ch);
                }
                false
            }
            _ => false,
        }
    }

    fn accepts_char(&self, ch: char) -> bool {
        match self.focus {
            InputField::Bin | InputField::MinReads => ch.is_ascii_digit(),
            InputField::Length => ch.is_ascii_digit() || ch == '-',
            InputField::ShowSkipped => false,
        }
    }

    fn type_char(&mut self, ch: char) {
        if self.focus == InputField::ShowSkipped {
            return;
        }
        if self.replace_on_type {
            if let Some(input) = self.active_input_mut() {
                input.clear();
            }
            self.replace_on_type = false;
        }
        if let Some(input) = self.active_input_mut() {
            input.push(ch);
        }
        self.apply_active_input();
    }

    fn clear_active_input(&mut self) {
        if self.focus == InputField::ShowSkipped {
            return;
        }
        self.replace_on_type = false;
        if let Some(input) = self.active_input_mut() {
            input.clear();
        }
        self.apply_active_input();
    }

    fn active_input_mut(&mut self) -> Option<&mut String> {
        match self.focus {
            InputField::Bin => Some(&mut self.bin_input),
            InputField::Length => Some(&mut self.length_input),
            InputField::MinReads => Some(&mut self.min_reads_input),
            InputField::ShowSkipped => None,
        }
    }

    fn normalize_active_input(&mut self) {
        match self.focus {
            InputField::Bin => {
                if self.bin_input.parse::<u64>().ok() != Some(self.bin_length) {
                    self.bin_input = self.bin_length.to_string();
                }
            }
            InputField::Length => {
                let parsed = if self.length_input.trim().is_empty() {
                    Some(None)
                } else {
                    self.length_input
                        .trim()
                        .parse::<LengthRange>()
                        .ok()
                        .map(Some)
                };
                if parsed != Some(self.length_range) {
                    self.length_input = self
                        .length_range
                        .map(LengthRange::input_text)
                        .unwrap_or_default();
                }
            }
            InputField::MinReads => {
                let parsed = if self.min_reads_input.trim().is_empty() {
                    Some(0)
                } else {
                    self.min_reads_input.trim().parse::<u64>().ok()
                };
                if parsed != Some(self.min_reads) {
                    self.min_reads_input = self.min_reads.to_string();
                }
            }
            InputField::ShowSkipped => {}
        }
        self.message = None;
    }

    fn apply_active_input(&mut self) {
        match self.focus {
            InputField::Bin => match self.bin_input.parse::<u64>() {
                Ok(value) if value > 0 => {
                    self.bin_length = value;
                    self.message = None;
                    self.refresh();
                }
                Ok(_) => self.set_error("Bin width must be at least 1"),
                Err(_) => self.set_error("Bin width must be a positive integer"),
            },
            InputField::Length => {
                let text = self.length_input.trim();
                if text.is_empty() {
                    self.length_range = None;
                    self.message = None;
                    self.recompute_included_counts();
                    self.refresh();
                } else {
                    match text.parse::<LengthRange>() {
                        Ok(range) => {
                            self.length_range = Some(range);
                            self.message = None;
                            self.recompute_included_counts();
                            self.refresh();
                        }
                        Err(error) => self.set_error(error),
                    }
                }
            }
            InputField::MinReads => {
                let text = self.min_reads_input.trim();
                if text.is_empty() {
                    self.min_reads = 0;
                    self.message = None;
                    self.refresh();
                } else {
                    match text.parse::<u64>() {
                        Ok(min_reads) => {
                            self.min_reads = min_reads;
                            self.message = None;
                            self.refresh();
                        }
                        Err(_) => self.set_error("Min reads must be a non-negative integer"),
                    }
                }
            }
            InputField::ShowSkipped => {}
        }
    }

    fn set_error(&mut self, text: impl Into<String>) {
        self.message = Some(Message {
            text: text.into(),
            error: true,
        });
    }

    fn select_relative(&mut self, delta: isize) {
        self.normalize_active_input();
        let visible = self.visible_file_indices();
        if visible.len() <= 1 {
            return;
        }
        let current = visible.iter().position(|&index| index == self.selected);
        let next = match current {
            Some(position) if delta < 0 => (position + visible.len() - 1) % visible.len(),
            Some(position) => (position + 1) % visible.len(),
            None if delta < 0 => visible.len() - 1,
            None => 0,
        };
        self.selected = visible[next];
        self.refresh();
    }

    fn toggle_show_skipped(&mut self) {
        self.show_skipped = !self.show_skipped;
        self.replace_on_type = true;
        self.message = None;
        self.refresh();
    }

    fn recompute_included_counts(&mut self) {
        self.included_counts = self
            .files
            .iter()
            .map(|file| hist::included_read_count(file, self.length_range).ok())
            .collect();
    }

    fn visible_file_indices(&self) -> Vec<usize> {
        if self.show_skipped {
            return (0..self.files.len()).collect();
        }
        self.files
            .iter()
            .enumerate()
            .filter_map(|(index, _)| {
                self.included_counts
                    .get(index)
                    .copied()
                    .flatten()
                    .is_none_or(|count| count >= self.min_reads)
                    .then_some(index)
            })
            .collect()
    }

    fn ensure_selected_visible(&mut self) {
        if self.show_skipped {
            return;
        }
        let visible = self.visible_file_indices();
        if visible.is_empty() || visible.contains(&self.selected) {
            return;
        }
        self.selected = visible[0];
    }

    fn refresh(&mut self) {
        self.ensure_selected_visible();
        let file = &self.files[self.selected];
        match hist::calculate_histogram(file, self.bin_length, self.length_range) {
            Ok(histogram) => self.histogram = Some(histogram),
            Err(error) => {
                self.histogram = None;
                self.set_error(format!("{error:#}"));
            }
        }
    }

    fn render(&self, frame: &mut Frame) {
        let area = frame.area();
        if area.width < 60 || area.height < 12 {
            let message =
                Paragraph::new("Terminal is too small for fast hist\nResize to at least 60 x 12")
                    .alignment(Alignment::Center)
                    .block(Block::bordered().title(" fast hist "));
            frame.render_widget(message, area);
            return;
        }

        let [header_area, body_area, controls_area] = Layout::vertical([
            Constraint::Length(1),
            Constraint::Min(6),
            Constraint::Length(1),
        ])
        .areas(area);

        self.render_header(frame, header_area);
        if body_area.width >= 72 {
            let [files_area, chart_area] =
                Layout::horizontal([Constraint::Length(28), Constraint::Min(40)]).areas(body_area);
            self.render_files(frame, files_area);
            self.render_chart(frame, chart_area);
        } else {
            let files_height =
                (self.files.len() as u16 + 2).clamp(3, (body_area.height / 3).max(3));
            let [files_area, chart_area] =
                Layout::vertical([Constraint::Length(files_height), Constraint::Min(4)])
                    .areas(body_area);
            self.render_files(frame, files_area);
            self.render_chart(frame, chart_area);
        }
        self.render_controls(frame, controls_area);
    }

    fn render_header(&self, frame: &mut Frame, area: Rect) {
        let file = &self.files[self.selected];
        let badge = " fast hist ";
        let badge_width = badge.width();
        let name = display_name(&file.file);
        let mut metadata = vec![
            format!("n={}", hist::format_u64(file.num_seqs)),
            format!("min={}", hist::format_u64(file.min_len)),
            format!("max={}", hist::format_u64(file.max_len)),
            format!("N50={}", hist::format_u64(file.n50)),
        ];
        if let Some(histogram) = &self.histogram {
            metadata.push(format!(
                "shown={}",
                hist::format_u64(histogram.included_count)
            ));
        }
        let mut format_type = String::new();
        if !file.format.trim().is_empty() {
            format_type.push_str(file.format.trim());
        }
        if !file.seq_type.trim().is_empty() {
            if !format_type.is_empty() {
                format_type.push('/');
            }
            format_type.push_str(file.seq_type.trim());
        }
        if !format_type.is_empty() {
            metadata.push(format_type);
        }

        let width = area.width as usize;
        let min_name_width = name.width().min(12);
        let metadata_width =
            |parts: &[String]| -> usize { parts.iter().map(|part| part.width() + 2).sum() };
        while !metadata.is_empty()
            && badge_width + 2 + min_name_width + metadata_width(&metadata) > width
        {
            metadata.pop();
        }

        let name_width = width.saturating_sub(badge_width + 2 + metadata_width(&metadata));
        let shown_name = truncate_width(name, name_width);
        let mut spans = vec![Span::styled(
            badge,
            Style::default()
                .fg(Color::Black)
                .bg(ACCENT)
                .add_modifier(Modifier::BOLD),
        )];
        if !shown_name.is_empty() {
            spans.push(Span::raw("  "));
            spans.push(Span::styled(
                shown_name,
                Style::default().add_modifier(Modifier::BOLD),
            ));
        }
        for part in metadata {
            spans.push(Span::styled(
                format!("  {part}"),
                Style::default().fg(MUTED),
            ));
        }
        frame.render_widget(Paragraph::new(Line::from(spans)), area);
    }

    fn render_files(&self, frame: &mut Frame, area: Rect) {
        let visible = self.visible_file_indices();
        let title = if visible.len() == self.files.len() {
            " Files ".to_string()
        } else {
            format!(" Files {}/{} ", visible.len(), self.files.len())
        };
        let block = Block::bordered()
            .title(title)
            .border_style(Style::default().fg(ACCENT));
        let items: Vec<ListItem> = visible
            .iter()
            .map(|&index| {
                let file = &self.files[index];
                ListItem::new(format!(
                    "{}  n={}",
                    display_name(&file.file),
                    hist::format_u64(file.num_seqs)
                ))
            })
            .collect();
        let list = List::new(items)
            .block(block)
            .highlight_symbol("▶ ")
            .highlight_style(
                Style::default()
                    .fg(Color::Black)
                    .bg(ACCENT)
                    .add_modifier(Modifier::BOLD),
            );

        let selected_row = visible.iter().position(|&index| index == self.selected);
        let visible_rows = area.height.saturating_sub(2) as usize;
        let offset = match selected_row {
            Some(row) if visible_rows > 0 && row >= visible_rows => row + 1 - visible_rows,
            _ => 0,
        };
        let mut state = ListState::default()
            .with_selected(selected_row)
            .with_offset(offset);
        frame.render_stateful_widget(list, area, &mut state);
    }

    fn render_chart(&self, frame: &mut Frame, area: Rect) {
        let base_block = Block::bordered();
        let inner = base_block.inner(area);
        let histogram = self.histogram.as_ref();
        let scale = histogram
            .and_then(|histogram| compute_chart_scale(inner, &histogram.bins, self.bin_length));
        let range_label = self
            .length_range
            .map(LengthRange::label)
            .unwrap_or_else(|| "all".to_string());
        let peak = scale.as_ref().map(|scale| scale.peak).or_else(|| {
            histogram.and_then(|histogram| histogram.bins.iter().map(|bin| bin.count).max())
        });
        let mut title_parts = vec![
            format!("bin={}bp", hist::format_u64(self.bin_length)),
            format!("range={range_label}"),
        ];
        if let Some(peak) = peak {
            title_parts.push(format!("peak={}", hist::format_u64(peak)));
        }
        let title = append_title_parts(
            " Histogram ",
            &title_parts,
            area.width.saturating_sub(2) as usize,
        );
        let block = base_block
            .title(title)
            .border_style(Style::default().fg(ACCENT));
        frame.render_widget(block, area);
        if inner.width == 0 || inner.height == 0 {
            return;
        }

        let Some(histogram) = histogram else {
            render_centered_message(frame, inner, "Unable to render histogram", ERROR);
            return;
        };

        if histogram.included_count < self.min_reads {
            render_centered_message(
                frame,
                inner,
                &format!(
                    "Skipped: {} included reads < --min-reads {}",
                    hist::format_u64(histogram.included_count),
                    hist::format_u64(self.min_reads)
                ),
                Color::Yellow,
            );
            return;
        }

        if histogram.bins.is_empty() {
            render_centered_message(frame, inner, "No reads in the selected length range", MUTED);
            return;
        }

        let Some(scale) = scale else {
            render_centered_message(frame, inner, "Chart area is too small", MUTED);
            return;
        };
        let [plot_area, x_axis_area, x_labels_area] = Layout::vertical([
            Constraint::Min(1),
            Constraint::Length(1),
            Constraint::Length(1),
        ])
        .areas(inner);
        let y_width = (scale.y_label_width + 2) as u16;
        let [y_axis_area, bars_area] =
            Layout::horizontal([Constraint::Length(y_width), Constraint::Min(1)]).areas(plot_area);

        let (bar_width, bar_gap) = bar_dimensions(bars_area.width, scale.columns.len());
        let bars: Vec<Bar> = scale
            .columns
            .iter()
            .map(|&count| Bar::default().value(count).text_value(""))
            .collect();
        let color = BAR_COLORS[self.selected % BAR_COLORS.len()];
        let chart = BarChart::default()
            .data(BarGroup::new(bars))
            .max(scale.axis_max)
            .bar_width(bar_width)
            .bar_gap(bar_gap)
            .bar_style(Style::default().fg(color));
        frame.render_widget(chart, bars_area);

        render_y_axis(
            frame,
            y_axis_area,
            scale.axis_max,
            &scale.y_ticks,
            scale.y_label_width,
        );

        let x_axis_line = format!(
            "{}└{}",
            " ".repeat(y_width.saturating_sub(1) as usize),
            "─".repeat(bars_area.width as usize)
        );
        frame.render_widget(
            Paragraph::new(x_axis_line).style(Style::default().fg(MUTED)),
            x_axis_area,
        );

        for label in x_axis_labels(bars_area.width, scale.x_min, scale.x_max) {
            let label_width = label.text.width() as u16;
            let label_area = Rect {
                x: bars_area.x + label.offset,
                y: x_labels_area.y,
                width: label_width,
                height: 1,
            };
            frame.render_widget(
                Paragraph::new(label.text).style(Style::default().fg(MUTED)),
                label_area,
            );
        }
    }

    fn render_controls(&self, frame: &mut Frame, area: Rect) {
        if area.width == 0 || area.height == 0 {
            return;
        }

        let focused_style = Style::default()
            .fg(Color::Black)
            .bg(ACCENT)
            .add_modifier(Modifier::BOLD);
        let value_style = Style::default().add_modifier(Modifier::BOLD);
        let label_style = Style::default().fg(MUTED);
        let min_reads_fallback = self.min_reads.to_string();
        let bin_fallback = self.bin_length.to_string();
        let fields = [
            (
                "Bin",
                input_display(
                    &self.bin_input,
                    self.focus == InputField::Bin,
                    &bin_fallback,
                ),
                self.focus == InputField::Bin,
            ),
            (
                "Range",
                input_display(&self.length_input, self.focus == InputField::Length, "all"),
                self.focus == InputField::Length,
            ),
            (
                "Min",
                input_display(
                    &self.min_reads_input,
                    self.focus == InputField::MinReads,
                    &min_reads_fallback,
                ),
                self.focus == InputField::MinReads,
            ),
            (
                "Skipped",
                format!("[{}]", if self.show_skipped { "show" } else { "hide" }),
                self.focus == InputField::ShowSkipped,
            ),
        ];
        let mut spans = Vec::new();
        for (index, (label, value, focused)) in fields.into_iter().enumerate() {
            if index > 0 {
                spans.push(Span::raw("  "));
            }
            spans.push(Span::styled(label, label_style));
            spans.push(Span::styled(
                value,
                if focused { focused_style } else { value_style },
            ));
        }
        spans.push(Span::styled(
            format!("  {}/{}", self.selected + 1, self.files.len()),
            label_style,
        ));
        if let Some(message) = &self.message {
            spans.push(Span::styled(
                format!("  ! {}", message.text),
                Style::default().fg(if message.error { ERROR } else { MUTED }),
            ));
        }
        frame.render_widget(Paragraph::new(Line::from(spans)), area);
    }
}

struct ChartScale {
    columns: Vec<u64>,
    x_min: u64,
    x_max: u64,
    peak: u64,
    axis_max: u64,
    y_ticks: Vec<u64>,
    y_label_width: usize,
}

fn compute_chart_scale(inner: Rect, bins: &[hist::Bin], bin_length: u64) -> Option<ChartScale> {
    if bins.is_empty() || inner.width < 10 || inner.height < 3 {
        return None;
    }

    let plot_height = inner.height - 2;
    let mut y_label_width = 1usize;
    for _ in 0..21 {
        let y_width = (y_label_width + 2) as u16;
        let bars_width = inner.width.checked_sub(y_width)?;
        if bars_width == 0 {
            return None;
        }
        let max_bars = (bars_width / 2).max(1) as usize;
        let (columns, x_min, x_max) = hist::histogram_columns(bins, bin_length, max_bars);
        let peak = columns.iter().copied().max().unwrap_or(0).max(1);
        let (axis_max, y_ticks) = y_axis_scale(peak, plot_height);
        let needed = hist::format_u64(axis_max).width().max(1);
        if needed <= y_label_width {
            return Some(ChartScale {
                columns,
                x_min,
                x_max,
                peak,
                axis_max,
                y_ticks,
                y_label_width,
            });
        }
        y_label_width = needed;
    }
    None
}

fn y_axis_scale(max_count: u64, plot_height: u16) -> (u64, Vec<u64>) {
    let max_count = max_count.max(1);
    let target_ticks = ((plot_height as u64 + 1) / 3).clamp(2, 6);
    let step = hist::nice_step_u64(max_count, target_ticks).max(1);
    let axis_max = max_count.div_ceil(step).saturating_mul(step).max(step);
    let mut ticks = Vec::new();
    let mut value = 0u64;
    loop {
        ticks.push(value);
        if value >= axis_max {
            break;
        }
        let next = value.saturating_add(step);
        if next <= value || next > axis_max {
            if value < axis_max {
                ticks.push(axis_max);
            }
            break;
        }
        value = next;
    }
    (axis_max, ticks)
}

fn render_y_axis(frame: &mut Frame, area: Rect, axis_max: u64, ticks: &[u64], label_width: usize) {
    let height = area.height as usize;
    if height == 0 {
        return;
    }

    let mut rows = vec![None; height];
    if height == 1 {
        rows[0] = Some(axis_max);
    } else {
        rows[0] = Some(axis_max);
        rows[height - 1] = Some(0);
        for &tick in ticks {
            if tick == 0 || tick == axis_max {
                continue;
            }
            let from_top = ((axis_max - tick) as u128 * (height - 1) as u128
                + axis_max as u128 / 2)
                / axis_max as u128;
            let row = from_top as usize;
            if row > 0 && row < height - 1 && rows[row].is_none() {
                rows[row] = Some(tick);
            }
        }
    }

    let lines: Vec<Line> = rows
        .into_iter()
        .map(|tick| match tick {
            Some(value) => Line::from(format!(
                "{:>width$} ┤",
                hist::format_u64(value),
                width = label_width
            )),
            None => Line::from(format!("{:>width$} │", "", width = label_width)),
        })
        .collect();
    frame.render_widget(
        Paragraph::new(lines).style(Style::default().fg(MUTED)),
        area,
    );
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct AxisLabel {
    offset: u16,
    text: String,
}

fn axis_tick_values(min: u64, max: u64, target_ticks: u64) -> Vec<u64> {
    if min >= max {
        return vec![min];
    }
    let step = hist::nice_step_u64(max - min, target_ticks).max(1);
    let mut values = vec![min];
    let first = min.div_ceil(step).saturating_mul(step);
    let mut value = if first <= min {
        first.saturating_add(step)
    } else {
        first
    };
    while value > min && value < max {
        values.push(value);
        match value.checked_add(step) {
            Some(next) if next > value => value = next,
            _ => break,
        }
    }
    values.push(max);
    values.sort_unstable();
    values.dedup();
    values
}

fn x_axis_labels(width: u16, x_min: u64, x_max: u64) -> Vec<AxisLabel> {
    if width == 0 {
        return Vec::new();
    }

    let max_width = width as usize;
    if x_min >= x_max {
        let text = truncate_width(&format!("{} bp", hist::format_u64(x_min)), max_width);
        let label_width = text.width() as u16;
        return vec![AxisLabel {
            offset: (width - label_width) / 2,
            text,
        }];
    }

    let target_ticks = (width / 14).clamp(2, 5) as u64;
    let values = axis_tick_values(x_min, x_max, target_ticks);
    let first_value = values[0];
    let last_value = *values.last().unwrap_or(&x_max);
    let first_text = truncate_width(&hist::format_u64(first_value), max_width);
    let last_text = truncate_width(&format!("{} bp", hist::format_u64(last_value)), max_width);
    let first_width = first_text.width() as u16;
    let last_width = last_text.width() as u16;
    if first_width + last_width + 1 > width {
        let offset = width.saturating_sub(last_width);
        return vec![AxisLabel {
            offset,
            text: last_text,
        }];
    }

    let mut result = vec![AxisLabel {
        offset: 0,
        text: first_text,
    }];
    let mut cursor = first_width + 1;
    let last_start = width - last_width;
    let span = x_max - x_min;
    for value in values
        .into_iter()
        .filter(|&value| value > first_value && value < last_value)
    {
        let text = truncate_width(&hist::format_u64(value), max_width);
        let text_width = text.width() as u16;
        if text_width == 0 || cursor.saturating_add(text_width) >= last_start {
            continue;
        }
        let position =
            ((value - x_min) as u128 * width.saturating_sub(1) as u128 / span as u128) as u16;
        let centered = position
            .saturating_sub(text_width / 2)
            .min(width - text_width);
        if centered >= cursor && centered + text_width < last_start {
            result.push(AxisLabel {
                offset: centered,
                text,
            });
            cursor = centered + text_width + 1;
        }
    }
    result.push(AxisLabel {
        offset: last_start,
        text: last_text,
    });
    result
}

fn truncate_width(text: &str, max_width: usize) -> String {
    if max_width == 0 {
        return String::new();
    }
    if text.width() <= max_width {
        return text.to_string();
    }
    if max_width == 1 {
        return "…".to_string();
    }

    let mut result = String::new();
    let mut width = 0usize;
    for ch in text.chars() {
        let ch_width = ch.width().unwrap_or(0);
        if width + ch_width + 1 > max_width {
            break;
        }
        result.push(ch);
        width += ch_width;
    }
    result.push('…');
    result
}

fn append_title_parts(prefix: &str, parts: &[String], max_width: usize) -> String {
    let mut title = prefix.to_string();
    let mut used = title.width();
    for part in parts {
        let segment = format!("· {part} ");
        if used + segment.width() > max_width {
            break;
        }
        title.push_str(&segment);
        used += segment.width();
    }
    title
}

fn input_display(value: &str, focused: bool, fallback: &str) -> String {
    if focused {
        if value.is_empty() {
            "[▏]".to_string()
        } else {
            format!("[{value}▏]")
        }
    } else if value.is_empty() {
        format!("[{fallback}]")
    } else {
        format!("[{value}]")
    }
}

fn display_name(path: &str) -> &str {
    if path == "-" {
        return path;
    }
    Path::new(path)
        .file_name()
        .and_then(|name| name.to_str())
        .unwrap_or(path)
}

fn bar_dimensions(width: u16, count: usize) -> (u16, u16) {
    if count == 0 {
        return (width.max(1), 0);
    }
    let count = count as u16;
    if count == 1 {
        return (width.max(1), 0);
    }

    let with_gaps = count.saturating_mul(2).saturating_sub(1);
    if width >= with_gaps {
        let bar_width = (width.saturating_sub(count - 1) / count).max(1);
        (bar_width, 1)
    } else {
        ((width / count).max(1), 0)
    }
}

fn render_centered_message(frame: &mut Frame, area: Rect, text: &str, color: Color) {
    let row = Rect {
        x: area.x,
        y: area.y + area.height.saturating_sub(1) / 2,
        width: area.width,
        height: 1,
    };
    frame.render_widget(
        Paragraph::new(text)
            .alignment(Alignment::Center)
            .style(Style::default().fg(color)),
        row,
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::report::ReadLengths;
    use ratatui::Terminal;
    use ratatui::backend::TestBackend;
    use ratatui::buffer::Buffer;

    fn report(name: &str, values: &[[u64; 2]]) -> FileReport {
        let num_seqs = values.iter().map(|entry| entry[1]).sum();
        FileReport {
            file: name.to_string(),
            num_seqs,
            min_len: values.iter().map(|entry| entry[0]).min().unwrap_or(0),
            max_len: values.iter().map(|entry| entry[0]).max().unwrap_or(0),
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: values.to_vec(),
            },
            ..FileReport::default()
        }
    }

    fn press(app: &mut HistTui, code: KeyCode) {
        app.handle_key(KeyEvent::new(code, KeyModifiers::NONE));
    }

    fn type_text(app: &mut HistTui, text: &str) {
        for ch in text.chars() {
            press(app, KeyCode::Char(ch));
        }
    }

    fn buffer_text(buffer: &Buffer) -> String {
        let width = buffer.area.width as usize;
        buffer
            .content()
            .chunks(width)
            .map(|row| row.iter().map(|cell| cell.symbol()).collect::<String>())
            .collect::<Vec<_>>()
            .join("\n")
    }

    fn render_text(app: &HistTui, width: u16, height: u16) -> String {
        let backend = TestBackend::new(width, height);
        let mut terminal = Terminal::new(backend).unwrap();
        terminal.draw(|frame| app.render(frame)).unwrap();
        buffer_text(terminal.backend().buffer())
    }

    #[test]
    fn bin_edits_update_histogram_live() {
        let files = vec![report("a.fq", &[[2, 1], [10, 3], [20, 4]])];
        let mut app = HistTui::new(files, 10, None, 0);
        assert_eq!(app.histogram.as_ref().unwrap().bins.len(), 3);

        type_text(&mut app, "20");
        assert_eq!(app.bin_length, 20);
        assert_eq!(app.bin_input, "20");
        assert_eq!(app.histogram.as_ref().unwrap().bins.len(), 2);

        press(&mut app, KeyCode::Backspace);
        assert_eq!(app.bin_length, 2);
        assert_eq!(app.bin_input, "2");
    }

    #[test]
    fn length_edits_support_ranges_and_clear() {
        let files = vec![report("a.fq", &[[4, 2], [10, 3], [30, 1]])];
        let mut app = HistTui::new(files, 10, None, 0);

        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::Length);

        type_text(&mut app, "4-10");
        assert_eq!(app.length_range, LengthRange::new(4, 10));
        assert_eq!(app.histogram.as_ref().unwrap().included_count, 5);
        assert!(app.message.is_none());

        press(&mut app, KeyCode::Char('c'));
        assert_eq!(app.length_input, "");
        assert_eq!(app.length_range, None);
        assert_eq!(app.histogram.as_ref().unwrap().included_count, 6);

        type_text(&mut app, "-");
        assert!(app.message.as_ref().is_some_and(|message| message.error));
        assert_eq!(app.length_range, None);
    }

    #[test]
    fn tab_cycles_all_input_fields() {
        let files = vec![report("a.fq", &[[10, 1]])];
        let mut app = HistTui::new(files, 10, None, 0);

        assert_eq!(app.focus, InputField::Bin);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::Length);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::MinReads);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::ShowSkipped);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::Bin);

        press(&mut app, KeyCode::BackTab);
        assert_eq!(app.focus, InputField::ShowSkipped);
        press(&mut app, KeyCode::BackTab);
        assert_eq!(app.focus, InputField::MinReads);
    }

    #[test]
    fn min_reads_edits_update_skip_state_and_clear() {
        let files = vec![report("a.fq", &[[10, 2], [20, 3]])];
        let mut app = HistTui::new(files, 10, None, 0);
        assert_eq!(app.histogram.as_ref().unwrap().included_count, 5);

        press(&mut app, KeyCode::Tab);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::MinReads);

        type_text(&mut app, "6");
        assert_eq!(app.min_reads, 6);
        assert_eq!(app.min_reads_input, "6");
        assert!(app.message.is_none());

        let text = render_text(&app, 80, 24);
        assert!(text.contains("Skipped: 5 included reads < --min-reads 6"));

        press(&mut app, KeyCode::Char('c'));
        assert_eq!(app.min_reads_input, "");
        assert_eq!(app.min_reads, 0);

        type_text(&mut app, "5");
        assert_eq!(app.min_reads, 5);
        let text = render_text(&app, 80, 24);
        assert!(!text.contains("Skipped:"));
        assert!(text.contains("Histogram"));

        press(&mut app, KeyCode::Backspace);
        assert_eq!(app.min_reads_input, "");
        assert_eq!(app.min_reads, 0);
    }

    #[test]
    fn arrow_keys_switch_files_and_rebuild_histogram() {
        let files = vec![
            report("a.fq", &[[10, 2]]),
            report("b.fq", &[[20, 5], [30, 1]]),
        ];
        let mut app = HistTui::new(files, 10, None, 0);
        assert_eq!(app.selected, 0);
        assert_eq!(app.histogram.as_ref().unwrap().included_count, 2);

        press(&mut app, KeyCode::Down);
        assert_eq!(app.selected, 1);
        assert_eq!(app.histogram.as_ref().unwrap().included_count, 6);

        press(&mut app, KeyCode::Up);
        assert_eq!(app.selected, 0);
    }

    #[test]
    fn toggles_show_skipped_filter_for_left_file_list() {
        let files = vec![
            report("small.fq", &[[10, 2]]),
            report("large.fq", &[[10, 6]]),
        ];
        let mut app = HistTui::new(files, 10, None, 5);
        assert!(app.show_skipped);
        assert_eq!(app.visible_file_indices(), vec![0, 1]);

        press(&mut app, KeyCode::Tab);
        press(&mut app, KeyCode::Tab);
        press(&mut app, KeyCode::Tab);
        assert_eq!(app.focus, InputField::ShowSkipped);

        press(&mut app, KeyCode::Char(' '));
        assert!(!app.show_skipped);
        assert_eq!(app.visible_file_indices(), vec![1]);
        assert_eq!(app.selected, 1);

        let text = render_text(&app, 100, 24);
        assert!(text.contains("Skipped[hide]"));
        assert!(text.contains("Files 1/2"));
        assert!(text.contains("large.fq"));
        assert!(!text.contains("small.fq"));

        press(&mut app, KeyCode::Enter);
        assert!(app.show_skipped);
        assert_eq!(app.visible_file_indices(), vec![0, 1]);
    }

    #[test]
    fn axes_adapt_to_plot_dimensions() {
        let narrow = x_axis_labels(32, 0, 1000);
        let wide = x_axis_labels(80, 0, 1000);
        assert!(wide.len() > narrow.len());
        for (labels, width) in [(&narrow, 32u16), (&wide, 80u16)] {
            assert_eq!(labels.first().unwrap().offset, 0);
            let mut previous_end = 0;
            for label in labels {
                let label_width = label.text.width() as u16;
                assert!(label.offset >= previous_end);
                assert!(label.offset + label_width <= width);
                previous_end = label.offset + label_width;
            }
            let last = labels.last().unwrap();
            assert!(last.text.ends_with("bp"));
            assert_eq!(last.offset + last.text.width() as u16, width);
        }

        let (short_max, short_ticks) = y_axis_scale(12, 6);
        let (tall_max, tall_ticks) = y_axis_scale(12, 15);
        assert!(short_max >= 12);
        assert!(tall_max >= 12);
        assert_eq!(short_ticks.first().copied(), Some(0));
        assert_eq!(short_ticks.last().copied(), Some(short_max));
        assert_eq!(tall_ticks.first().copied(), Some(0));
        assert_eq!(tall_ticks.last().copied(), Some(tall_max));
        assert!(tall_ticks.len() >= short_ticks.len());
    }

    #[test]
    fn renders_compact_controls_and_file_metadata() {
        let files = vec![
            report("sample1.fq.gz", &[[2, 2], [10, 5], [20, 3]]),
            report("sample2.fq.gz", &[[5, 1], [15, 4]]),
        ];
        let app = HistTui::new(files, 10, Some(LengthRange::upper(20)), 0);
        let text = render_text(&app, 100, 24);

        assert!(text.contains("fast hist"));
        assert!(text.contains("sample1.fq.gz"));
        assert!(text.contains("sample2.fq.gz"));
        assert!(text.contains("n=10"));
        assert!(text.contains("min=2"));
        assert!(text.contains("max=20"));
        assert!(text.contains("N50=0"));
        assert!(text.contains("shown=10"));

        let controls = text
            .lines()
            .find(|line| line.contains("Bin["))
            .expect("control line");
        assert!(controls.contains("Range[20]"));
        assert!(controls.contains("Min[0]"));
        assert!(controls.contains("Skipped[show]"));
        assert!(controls.contains("1/2"));
        assert!(!text.contains("Length syntax"));
        assert!(!text.contains("Tab: field"));
    }

    #[test]
    fn renders_interactive_histogram_ui() {
        let files = vec![
            report("sample1.fq.gz", &[[2, 2], [10, 5], [20, 3]]),
            report("sample2.fq.gz", &[[5, 1], [15, 4]]),
        ];
        let app = HistTui::new(files, 10, Some(LengthRange::upper(20)), 0);
        let text = render_text(&app, 100, 24);
        assert!(text.contains("Histogram"));
        assert!(text.contains("bin=10bp"));
        assert!(text.contains("range=<= 20"));
        assert!(text.contains("peak=5"));
        assert!(text.contains("30 bp"));
        assert!(text.contains('┤'));
        assert!(text.contains('└'));
        assert!(text.contains('█'));
        assert!(text.contains('▁') || text.contains('▂') || text.contains('▃'));
    }

    #[test]
    fn renders_at_minimum_terminal_size() {
        let files = vec![report("sample.fq", &[[2, 2], [10, 5], [20, 3]])];
        let app = HistTui::new(files, 10, None, 0);
        let text = render_text(&app, 60, 12);
        assert!(!text.contains("too small"));
        assert!(text.contains("Histogram"));
        assert!(text.contains("Bin[10▏]"));
        assert!(text.contains("Skipped[show]"));
        assert!(text.contains('└'));
    }
}
