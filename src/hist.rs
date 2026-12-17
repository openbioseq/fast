//! Read-length histogram and SVG rendering for `fast hist`.

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::str::FromStr;

use anyhow::{Context, Result, bail};

use crate::report::{FileReport, ReadLengths};

const SVG_WIDTH: f64 = 960.0;
const SVG_TOP: f64 = 18.0;
const SVG_BOTTOM: f64 = 18.0;
const PANEL_HEIGHT: f64 = 430.0;
const PANEL_GAP: f64 = 14.0;

const MIN_PLOT_LEFT: f64 = 74.0;
const PLOT_RIGHT: f64 = 930.0;
const PLOT_TOP: f64 = 72.0;
const PLOT_HEIGHT: f64 = 290.0;
const PANEL_TITLE_Y: f64 = 26.0;
const PANEL_SUBTITLE_Y: f64 = 48.0;
const X_TICK_LABEL_Y: f64 = 380.0;
const X_AXIS_TITLE_Y: f64 = 406.0;
const Y_AXIS_TITLE_X: f64 = 20.0;
const Y_TICK_FONT_SIZE: f64 = 11.0;
const TERMINAL_PLOT_WIDTH: usize = 48;
const TERMINAL_PLOT_HEIGHT: usize = 8;

const PALETTE: [&str; 6] = [
    "#4c78a8", "#f58518", "#54a24b", "#e45756", "#72b7b2", "#b279a2",
];

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Bin {
    pub(crate) start: u64,
    pub(crate) end: u64,
    pub(crate) count: u64,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Histogram {
    pub(crate) bins: Vec<Bin>,
    pub(crate) included_count: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LengthRange {
    start: u64,
    end: Option<u64>,
}

impl LengthRange {
    pub fn new(start: u64, end: u64) -> Option<Self> {
        (start <= end).then_some(Self {
            start,
            end: Some(end),
        })
    }

    pub fn upper(end: u64) -> Self {
        Self {
            start: 0,
            end: Some(end),
        }
    }

    pub fn lower(start: u64) -> Self {
        Self { start, end: None }
    }

    pub fn contains(self, length: u64) -> bool {
        length >= self.start && self.end.is_none_or(|end| length <= end)
    }

    pub fn label(self) -> String {
        match (self.start, self.end) {
            (0, Some(end)) => format!("<= {}", format_u64(end)),
            (start, None) => format!(">= {}", format_u64(start)),
            (start, Some(end)) => format!("{}-{}", format_u64(start), format_u64(end)),
        }
    }

    pub fn input_text(self) -> String {
        match (self.start, self.end) {
            (0, Some(end)) => end.to_string(),
            (start, None) => format!("{start}-"),
            (start, Some(end)) => format!("{start}-{end}"),
        }
    }
}

impl FromStr for LengthRange {
    type Err = String;

    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        let trimmed = s.trim();
        if trimmed.is_empty() {
            return Err("length range cannot be empty".to_string());
        }

        if let Some((start, end)) = trimmed.split_once('-') {
            let start = start.trim();
            let end = end.trim();
            if start.is_empty() {
                return Err(format!("invalid length range: {s:?}"));
            }
            let start = parse_range_bound(start, s)?;
            if end.is_empty() {
                return Ok(Self::lower(start));
            }
            let end = parse_range_bound(end, s)?;
            return Self::new(start, end)
                .ok_or_else(|| format!("range start must not exceed end: {s:?}"));
        }

        parse_range_bound(trimmed, s).map(Self::upper)
    }
}

fn parse_range_bound(text: &str, full: &str) -> std::result::Result<u64, String> {
    text.parse::<u64>()
        .map_err(|_| format!("invalid length range: {full:?}"))
}

struct Panel<'a> {
    file: &'a FileReport,
    bin_length: u64,
    length_range: Option<LengthRange>,
    included_count: u64,
    bins: Vec<Bin>,
}

impl<'a> Panel<'a> {
    fn new(
        file: &'a FileReport,
        bin_length: u64,
        length_range: Option<LengthRange>,
    ) -> Result<Self> {
        let (bins, included_count) = bin_read_lengths(&file.read_lengths, bin_length, length_range)
            .with_context(|| format!("invalid read_lengths for {}", file.file))?;
        Ok(Self {
            file,
            bin_length,
            length_range,
            included_count,
            bins,
        })
    }

    fn x_range(&self) -> (u64, u64) {
        if self.bins.is_empty() {
            (0, self.bin_length.max(1))
        } else {
            let min = self.bins.first().map(|b| b.start).unwrap_or(0);
            let max = self
                .bins
                .iter()
                .map(|b| b.end)
                .max()
                .unwrap_or_else(|| min.saturating_add(self.bin_length.max(1)));
            (min, max.max(min.saturating_add(1)))
        }
    }

    fn y_axis(&self) -> (u64, u64) {
        let max_count = self.bins.iter().map(|b| b.count).max().unwrap_or(0);
        let y_step = nice_step_u64(max_count.max(1), 5).max(1);
        let y_max = if max_count == 0 {
            y_step
        } else {
            max_count
                .div_ceil(y_step)
                .saturating_mul(y_step)
                .max(y_step)
        };
        (y_step, y_max)
    }

    fn y_label_width(&self) -> f64 {
        let (_, y_max) = self.y_axis();
        estimate_text_width(&format_u64(y_max), Y_TICK_FONT_SIZE)
    }

    fn title(&self) -> String {
        if self.file.file.is_empty() {
            "Read length distribution".to_string()
        } else {
            format!("Length distribution: {}", self.file.file)
        }
    }

    fn subtitle(&self) -> String {
        let mut subtitle = format!(
            "n = {}, sum = {} bp, min = {}, mean = {}, median = {}, max = {}, N50 = {}, bin = {} bp",
            format_u64(self.file.num_seqs),
            format_u64(self.file.sum_len),
            format_u64(self.file.min_len),
            format_float(self.file.avg_len),
            format_float(self.file.q2),
            format_u64(self.file.max_len),
            format_u64(self.file.n50),
            format_u64(self.bin_length),
        );
        if let Some(length_range) = self.length_range {
            write!(
                subtitle,
                ", range = {} bp, shown = {}/{} reads",
                length_range.label(),
                format_u64(self.included_count),
                format_u64(self.file.num_seqs),
            )
            .unwrap();
        }
        subtitle
    }

    fn terminal_subtitle(&self) -> String {
        let mut subtitle = format!(
            "n = {}, min = {}, max = {}, bin = {} bp",
            format_u64(self.file.num_seqs),
            format_u64(self.file.min_len),
            format_u64(self.file.max_len),
            format_u64(self.bin_length),
        );
        if let Some(length_range) = self.length_range {
            write!(
                subtitle,
                ", range = {} bp, shown = {}/{} reads",
                length_range.label(),
                format_u64(self.included_count),
                format_u64(self.file.num_seqs),
            )
            .unwrap();
        }
        subtitle
    }

    fn terminal_column_counts(&self) -> Vec<u64> {
        let mut columns = vec![0u64; TERMINAL_PLOT_WIDTH];
        let (x_min, x_max) = self.x_range();
        let span = x_max.saturating_sub(x_min).max(1) as u128;
        let cols = TERMINAL_PLOT_WIDTH as u128;
        let bin_length = self.bin_length.max(1) as u128;

        if bin_length * cols >= span {
            for (index, column) in columns.iter_mut().enumerate() {
                let mid = x_min as u128 + (2 * index as u128 + 1) * span / (2 * cols);
                let bin_index = self.bins.partition_point(|bin| bin.end as u128 <= mid);
                if let Some(bin) = self.bins.get(bin_index)
                    && (bin.start as u128) <= mid
                    && mid < bin.end as u128
                {
                    *column = bin.count;
                }
            }
        } else {
            for bin in &self.bins {
                let width = bin.end.saturating_sub(bin.start) as u128;
                let center_twice = 2 * bin.start as u128 + width;
                let relative = center_twice.saturating_sub(2 * x_min as u128);
                let index = ((relative * cols) / (2 * span)).min(cols - 1) as usize;
                columns[index] = columns[index].saturating_add(bin.count);
            }
        }

        columns
    }

    fn render_terminal(&self, output: &mut String) {
        writeln!(output, "{}", self.title()).unwrap();
        writeln!(output, "{}", self.terminal_subtitle()).unwrap();
        if self.bins.is_empty() {
            writeln!(output, "  (No reads)").unwrap();
            return;
        }

        let columns = self.terminal_column_counts();
        let max_count = columns.iter().copied().max().unwrap_or(0);
        if max_count == 0 {
            writeln!(output, "  (No reads)").unwrap();
            return;
        }

        let max_label = format_u64(max_count);
        let label_width = max_label.len();
        for level in (0..TERMINAL_PLOT_HEIGHT).rev() {
            let label = if level == TERMINAL_PLOT_HEIGHT - 1 {
                max_label.clone()
            } else if level == 0 {
                "0".to_string()
            } else {
                String::new()
            };
            let mut line = format!("{label:>label_width$} | ");
            for &count in &columns {
                let height = terminal_bar_height(count, max_count);
                line.push(if height > level { '#' } else { ' ' });
            }
            writeln!(output, "{}", line.trim_end()).unwrap();
        }

        writeln!(
            output,
            "{} +{}",
            " ".repeat(label_width),
            "-".repeat(TERMINAL_PLOT_WIDTH + 1)
        )
        .unwrap();

        let (x_min, x_max) = self.x_range();
        let min_label = format_u64(x_min);
        let max_label = format!("{} bp", format_u64(x_max));
        write!(output, "{}", " ".repeat(label_width + 3)).unwrap();
        let labels_width = min_label.len() + max_label.len();
        if labels_width < TERMINAL_PLOT_WIDTH {
            writeln!(
                output,
                "{min_label}{}{max_label}",
                " ".repeat(TERMINAL_PLOT_WIDTH - labels_width)
            )
            .unwrap();
        } else {
            writeln!(output, "{min_label}..{} bp", format_u64(x_max)).unwrap();
        }
    }

    fn render(&self, svg: &mut String, top: f64, color: &str, plot_left: f64) {
        let plot_top = top + PLOT_TOP;
        let plot_bottom = plot_top + PLOT_HEIGHT;
        let plot_width = PLOT_RIGHT - plot_left;
        let title = self.title();
        let subtitle = self.subtitle();

        writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"18\" font-weight=\"600\" fill=\"#111827\">{}</text>",
            SVG_WIDTH / 2.0,
            top + PANEL_TITLE_Y,
            escape_xml(&title)
        )
        .unwrap();
        writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#4b5563\">{}</text>",
            SVG_WIDTH / 2.0,
            top + PANEL_SUBTITLE_Y,
            escape_xml(&subtitle)
        )
        .unwrap();

        let (x_min, x_max) = self.x_range();
        let x_span = x_max.saturating_sub(x_min).max(1);
        let x_step = nice_step_u64(x_span, 8);
        let (y_step, y_max) = self.y_axis();

        writeln!(
            svg,
            "  <rect x=\"{plot_left:.1}\" y=\"{plot_top:.1}\" width=\"{plot_width:.1}\" height=\"{PLOT_HEIGHT:.1}\" fill=\"#ffffff\" stroke=\"#9ca3af\" stroke-width=\"1\"/>"
        )
        .unwrap();

        let x_scale = plot_width / x_span as f64;
        let y_scale = PLOT_HEIGHT / y_max as f64;

        let first_x_tick = x_min.div_ceil(x_step).saturating_mul(x_step);
        let mut x_tick = first_x_tick;
        let mut x_ticks = 0usize;
        while x_tick <= x_max && x_ticks < 1000 {
            let x = plot_left + x_tick.saturating_sub(x_min) as f64 * x_scale;
            writeln!(
                svg,
                "  <line x1=\"{x:.2}\" y1=\"{plot_top:.2}\" x2=\"{x:.2}\" y2=\"{plot_bottom:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>"
            )
            .unwrap();
            writeln!(
                svg,
                "  <text x=\"{x:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#374151\">{}</text>",
                top + X_TICK_LABEL_Y,
                format_u64(x_tick)
            )
            .unwrap();

            let Some(next) = x_tick.checked_add(x_step) else {
                break;
            };
            x_tick = next;
            x_ticks += 1;
        }

        let mut y_tick = 0u64;
        let mut y_ticks = 0usize;
        while y_tick <= y_max && y_ticks < 1000 {
            let y = plot_bottom - y_tick as f64 * y_scale;
            writeln!(
                svg,
                "  <line x1=\"{plot_left:.2}\" y1=\"{y:.2}\" x2=\"{PLOT_RIGHT:.2}\" y2=\"{y:.2}\" stroke=\"#e5e7eb\" stroke-width=\"1\"/>"
            )
            .unwrap();
            writeln!(
                svg,
                "  <text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\" font-family=\"sans-serif\" font-size=\"11\" fill=\"#374151\">{}</text>",
                plot_left - 10.0,
                y + 4.0,
                format_u64(y_tick)
            )
            .unwrap();

            let Some(next) = y_tick.checked_add(y_step) else {
                break;
            };
            y_tick = next;
            y_ticks += 1;
        }

        for bin in &self.bins {
            if bin.count == 0 {
                continue;
            }
            let x = plot_left + bin.start.saturating_sub(x_min) as f64 * x_scale;
            let full_width = (bin.end.saturating_sub(bin.start)) as f64 * x_scale;
            let max_width = (PLOT_RIGHT - x).max(0.5);
            let width = full_width.min(max_width).max(0.5);
            let height = (bin.count as f64 * y_scale).clamp(0.5, PLOT_HEIGHT);
            let y = plot_bottom - height;
            writeln!(
                svg,
                "  <rect x=\"{x:.2}\" y=\"{y:.2}\" width=\"{width:.2}\" height=\"{height:.2}\" fill=\"{color}\" fill-opacity=\"0.88\" stroke=\"{color}\" stroke-width=\"0.5\"/>"
            )
            .unwrap();
        }

        if self.bins.is_empty() {
            writeln!(
                svg,
                "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#6b7280\">No reads</text>",
                plot_left + plot_width / 2.0,
                plot_top + PLOT_HEIGHT / 2.0 + 5.0
            )
            .unwrap();
        }

        writeln!(
            svg,
            "  <rect x=\"{plot_left:.1}\" y=\"{plot_top:.1}\" width=\"{plot_width:.1}\" height=\"{PLOT_HEIGHT:.1}\" fill=\"none\" stroke=\"#374151\" stroke-width=\"1\"/>"
        )
        .unwrap();
        writeln!(
            svg,
            "  <text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#111827\">Read length (bp)</text>",
            plot_left + plot_width / 2.0,
            top + X_AXIS_TITLE_Y
        )
        .unwrap();
        let mid_y = plot_top + PLOT_HEIGHT / 2.0;
        writeln!(
            svg,
            "  <text x=\"{Y_AXIS_TITLE_X:.1}\" y=\"{mid_y:.1}\" transform=\"rotate(-90 {Y_AXIS_TITLE_X:.1} {mid_y:.1})\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"12\" fill=\"#111827\">Reads</text>"
        )
        .unwrap();
    }
}

fn prepare_panels<'a>(
    files: &'a [FileReport],
    bin_length: u64,
    length_range: Option<LengthRange>,
    min_reads: u64,
) -> Result<Vec<Panel<'a>>> {
    if files.is_empty() {
        bail!("no file statistics to plot");
    }
    if bin_length == 0 {
        bail!("bin length must be at least 1");
    }

    let mut panels: Vec<Panel<'_>> = files
        .iter()
        .map(|file| Panel::new(file, bin_length, length_range))
        .collect::<Result<_>>()?;
    panels.retain(|panel| panel.included_count >= min_reads);
    Ok(panels)
}

/// Render file summaries as a single SVG document.  Files with fewer reads
/// than `min_reads` after range filtering are skipped; each remaining
/// file gets its own panel with independent axes.
pub fn render_svg(
    files: &[FileReport],
    bin_length: u64,
    length_range: Option<LengthRange>,
    min_reads: u64,
) -> Result<String> {
    let panels = prepare_panels(files, bin_length, length_range, min_reads)?;
    if panels.is_empty() {
        return Ok(render_empty_svg(&format!(
            "No files have at least {min_reads} reads to plot"
        )));
    }

    let max_y_label_width = panels.iter().map(Panel::y_label_width).fold(0.0, f64::max);
    let plot_left = plot_left_for(max_y_label_width);
    let panel_count = panels.len();
    let total_height = SVG_TOP
        + panel_count as f64 * PANEL_HEIGHT
        + (panel_count.saturating_sub(1)) as f64 * PANEL_GAP
        + SVG_BOTTOM;

    let mut svg = String::new();
    writeln!(&mut svg, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>").unwrap();
    writeln!(
        &mut svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{SVG_WIDTH:.0}\" height=\"{total_height:.0}\" viewBox=\"0 0 {SVG_WIDTH:.0} {total_height:.0}\" role=\"img\" aria-label=\"Read length distribution\">"
    )
    .unwrap();
    writeln!(&mut svg, "  <title>Read length distribution</title>").unwrap();
    writeln!(
        &mut svg,
        "  <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>"
    )
    .unwrap();

    for (i, panel) in panels.iter().enumerate() {
        let top = SVG_TOP + i as f64 * (PANEL_HEIGHT + PANEL_GAP);
        panel.render(&mut svg, top, PALETTE[i % PALETTE.len()], plot_left);
    }

    writeln!(&mut svg, "</svg>").unwrap();
    Ok(svg)
}

/// Render a compact, approximate terminal plot for the same panels as
/// `render_svg`.
pub fn render_terminal(
    files: &[FileReport],
    bin_length: u64,
    length_range: Option<LengthRange>,
    min_reads: u64,
) -> Result<String> {
    let panels = prepare_panels(files, bin_length, length_range, min_reads)?;
    if panels.is_empty() {
        return Ok(format!(
            "No files have at least {min_reads} reads to plot\n"
        ));
    }

    let mut output = String::new();
    for (index, panel) in panels.iter().enumerate() {
        if index > 0 {
            output.push('\n');
        }
        panel.render_terminal(&mut output);
    }
    Ok(output)
}

fn render_empty_svg(message: &str) -> String {
    let mut svg = String::new();
    writeln!(&mut svg, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>").unwrap();
    writeln!(
        &mut svg,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{SVG_WIDTH:.0}\" height=\"160\" viewBox=\"0 0 {SVG_WIDTH:.0} 160\" role=\"img\" aria-label=\"Read length distribution\">"
    )
    .unwrap();
    writeln!(&mut svg, "  <title>Read length distribution</title>").unwrap();
    writeln!(
        &mut svg,
        "  <rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>"
    )
    .unwrap();
    writeln!(
        &mut svg,
        "  <text x=\"{:.0}\" y=\"85\" text-anchor=\"middle\" font-family=\"sans-serif\" font-size=\"14\" fill=\"#6b7280\">{}</text>",
        SVG_WIDTH / 2.0,
        escape_xml(message)
    )
    .unwrap();
    writeln!(&mut svg, "</svg>").unwrap();
    svg
}

fn bin_read_lengths(
    lengths: &ReadLengths,
    bin_length: u64,
    length_range: Option<LengthRange>,
) -> Result<(Vec<Bin>, u64)> {
    if bin_length == 0 {
        bail!("bin length must be at least 1");
    }

    validate_read_lengths_encoding(lengths)?;

    let mut counts: BTreeMap<u64, u64> = BTreeMap::new();
    let mut included_count = 0u64;
    for &[len, count] in &lengths.values {
        if length_range.is_some_and(|range| !range.contains(len)) {
            continue;
        }
        included_count = included_count.saturating_add(count);
        let start = (len / bin_length).saturating_mul(bin_length);
        let entry = counts.entry(start).or_insert(0);
        *entry = entry.saturating_add(count);
    }

    let bins = counts
        .into_iter()
        .filter(|&(_, count)| count > 0)
        .map(|(start, count)| Bin {
            start,
            end: start.saturating_add(bin_length),
            count,
        })
        .collect();
    Ok((bins, included_count))
}

fn validate_read_lengths_encoding(lengths: &ReadLengths) -> Result<()> {
    let encoding = lengths.encoding.trim();
    if !matches!(encoding, "" | "sorted_rle" | "rle" | "counts") {
        bail!("unsupported read_lengths encoding {encoding:?}");
    }
    Ok(())
}

pub(crate) fn included_read_count(
    file: &FileReport,
    length_range: Option<LengthRange>,
) -> Result<u64> {
    validate_read_lengths_encoding(&file.read_lengths)?;
    Ok(file
        .read_lengths
        .values
        .iter()
        .filter(|&&[len, _]| length_range.is_none_or(|range| range.contains(len)))
        .fold(0u64, |total, &[_, count]| total.saturating_add(count)))
}

pub(crate) fn calculate_histogram(
    file: &FileReport,
    bin_length: u64,
    length_range: Option<LengthRange>,
) -> Result<Histogram> {
    let (bins, included_count) = bin_read_lengths(&file.read_lengths, bin_length, length_range)
        .with_context(|| format!("invalid read_lengths for {}", file.file))?;
    Ok(Histogram {
        bins,
        included_count,
    })
}

/// Aggregate histogram bins into at most `max_columns` display columns while
/// preserving the horizontal range.
pub(crate) fn histogram_columns(
    bins: &[Bin],
    bin_length: u64,
    max_columns: usize,
) -> (Vec<u64>, u64, u64) {
    let max_columns = max_columns.max(1);
    let bin_length = bin_length.max(1);
    if bins.is_empty() {
        return (vec![0; max_columns], 0, bin_length);
    }

    let x_min = bins.first().map(|bin| bin.start).unwrap_or(0);
    let x_max = bins.iter().map(|bin| bin.end).max().unwrap_or(x_min);
    let span = x_max.saturating_sub(x_min).max(1);
    let slot_count = span.div_ceil(bin_length).max(1);

    if slot_count <= max_columns as u64 {
        let mut columns = vec![0u64; slot_count as usize];
        for bin in bins {
            let index = (bin.start.saturating_sub(x_min) / bin_length) as usize;
            if let Some(column) = columns.get_mut(index) {
                *column = column.saturating_add(bin.count);
            }
        }
        return (columns, x_min, x_max);
    }

    let mut columns = vec![0u64; max_columns];
    for bin in bins {
        let width = bin.end.saturating_sub(bin.start) as u128;
        let center_twice = 2 * bin.start as u128 + width;
        let relative = center_twice.saturating_sub(2 * x_min as u128);
        let index = ((relative * max_columns as u128) / (2 * span as u128))
            .min(max_columns as u128 - 1) as usize;
        columns[index] = columns[index].saturating_add(bin.count);
    }
    (columns, x_min, x_max)
}

pub(crate) fn nice_step_u64(value: u64, target_ticks: u64) -> u64 {
    if value == 0 {
        return 1;
    }

    let raw = (value as f64 / target_ticks.max(1) as f64).max(1.0);
    let magnitude = 10f64.powf(raw.log10().floor());
    let normalized = raw / magnitude;
    let factor = if normalized <= 1.0 {
        1.0
    } else if normalized <= 2.0 {
        2.0
    } else if normalized <= 5.0 {
        5.0
    } else {
        10.0
    };

    ((factor * magnitude).ceil() as u64).max(1)
}

fn terminal_bar_height(count: u64, max_count: u64) -> usize {
    if count == 0 || max_count == 0 {
        return 0;
    }
    let scaled = (count as u128 * TERMINAL_PLOT_HEIGHT as u128).div_ceil(max_count as u128);
    scaled.clamp(1, TERMINAL_PLOT_HEIGHT as u128) as usize
}

fn plot_left_for(max_y_label_width: f64) -> f64 {
    (Y_AXIS_TITLE_X + 26.0 + max_y_label_width).max(MIN_PLOT_LEFT)
}

fn estimate_text_width(text: &str, font_size: f64) -> f64 {
    text.chars()
        .map(|ch| match ch {
            '0'..='9' => 0.62 * font_size,
            ',' | '.' => 0.32 * font_size,
            _ => 0.56 * font_size,
        })
        .sum()
}

pub(crate) fn format_u64(value: u64) -> String {
    let s = value.to_string();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch);
    }
    out
}

fn format_float(value: f64) -> String {
    if !value.is_finite() {
        return "0".to_string();
    }
    let mut s = format!("{value:.2}");
    if s.contains('.') {
        while s.ends_with('0') {
            s.pop();
        }
        if s.ends_with('.') {
            s.pop();
        }
    }
    s
}

fn escape_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins_sorted_lengths_by_width() {
        let lengths = ReadLengths {
            encoding: "sorted_rle".to_string(),
            values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
        };
        assert_eq!(
            bin_read_lengths(&lengths, 10, None).unwrap(),
            (
                vec![
                    Bin {
                        start: 0,
                        end: 10,
                        count: 3,
                    },
                    Bin {
                        start: 10,
                        end: 20,
                        count: 4,
                    },
                    Bin {
                        start: 20,
                        end: 30,
                        count: 4,
                    },
                ],
                11,
            )
        );
    }

    #[test]
    fn length_range_filters_histogram_counts() {
        let lengths = ReadLengths {
            encoding: "sorted_rle".to_string(),
            values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
        };
        assert_eq!(
            bin_read_lengths(&lengths, 10, Some(LengthRange::upper(19))).unwrap(),
            (
                vec![
                    Bin {
                        start: 0,
                        end: 10,
                        count: 3,
                    },
                    Bin {
                        start: 10,
                        end: 20,
                        count: 4,
                    },
                ],
                7,
            )
        );
        assert_eq!(
            bin_read_lengths(&lengths, 10, Some(LengthRange::new(10, 19).unwrap())).unwrap(),
            (
                vec![Bin {
                    start: 10,
                    end: 20,
                    count: 4,
                }],
                4,
            )
        );
        assert_eq!(
            bin_read_lengths(&lengths, 10, Some(LengthRange::lower(10))).unwrap(),
            (
                vec![
                    Bin {
                        start: 10,
                        end: 20,
                        count: 4,
                    },
                    Bin {
                        start: 20,
                        end: 30,
                        count: 4,
                    },
                ],
                8,
            )
        );
    }

    #[test]
    fn aggregates_histogram_columns_for_display() {
        let lengths = ReadLengths {
            encoding: "sorted_rle".to_string(),
            values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
        };
        let (bins, _) = bin_read_lengths(&lengths, 10, None).unwrap();

        assert_eq!(histogram_columns(&bins, 10, 5), (vec![3, 4, 4], 0, 30));
        assert_eq!(histogram_columns(&bins, 10, 2), (vec![3, 8], 0, 30));
        assert_eq!(histogram_columns(&[], 10, 4), (vec![0; 4], 0, 10));

        let sparse = vec![
            Bin {
                start: 0,
                end: 10,
                count: 2,
            },
            Bin {
                start: 100,
                end: 110,
                count: 5,
            },
        ];
        let (columns, x_min, x_max) = histogram_columns(&sparse, 10, 20);
        assert_eq!((x_min, x_max), (0, 110));
        assert_eq!(columns.len(), 11);
        assert_eq!(columns[0], 2);
        assert_eq!(columns[10], 5);
        assert!(columns[1..10].iter().all(|&count| count == 0));
    }

    #[test]
    fn renders_svg_with_escaped_names_and_bars() {
        let file = FileReport {
            file: "a&b.fq.gz".to_string(),
            num_seqs: 5,
            sum_len: 63,
            min_len: 0,
            avg_len: 12.6,
            max_len: 25,
            q2: 10.0,
            n50: 10,
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
            },
            ..FileReport::default()
        };

        let svg = render_svg(&[file], 10, None, 0).unwrap();
        assert!(svg.starts_with("<?xml"));
        assert!(svg.contains("<svg "));
        assert!(svg.contains("a&amp;b.fq.gz"));
        assert!(svg.contains("Read length (bp)"));
        assert_eq!(svg.matches("fill-opacity=\"0.88\"").count(), 3);
    }

    #[test]
    fn wide_y_labels_reserve_space_for_reads_title() {
        let file = FileReport {
            file: "big.fq".to_string(),
            num_seqs: 1_000_000,
            sum_len: 10_000_000,
            min_len: 10,
            avg_len: 10.0,
            max_len: 10,
            q2: 10.0,
            n50: 10,
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: vec![[10, 1_000_000]],
            },
            ..FileReport::default()
        };

        let svg = render_svg(&[file], 10, None, 0).unwrap();
        let max_label_line = svg
            .lines()
            .find(|line| line.contains("text-anchor=\"end\"") && line.contains(">1,000,000<"))
            .unwrap();
        let tick_x: f64 = max_label_line
            .split("x=\"")
            .nth(1)
            .unwrap()
            .split('"')
            .next()
            .unwrap()
            .parse()
            .unwrap();
        let label_width = estimate_text_width("1,000,000", Y_TICK_FONT_SIZE);
        assert!(tick_x - label_width > Y_AXIS_TITLE_X + 12.0);
        assert!(svg.contains("transform=\"rotate(-90 20.0"));
    }

    #[test]
    fn renders_compact_terminal_histogram() {
        let file = FileReport {
            file: "a&b.fq.gz".to_string(),
            num_seqs: 5,
            min_len: 0,
            max_len: 25,
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
            },
            ..FileReport::default()
        };

        let preview = render_terminal(&[file], 10, None, 0).unwrap();
        let lines: Vec<&str> = preview.lines().collect();
        assert_eq!(lines.len(), 12);
        assert_eq!(lines[0], "Length distribution: a&b.fq.gz");
        assert_eq!(lines[1], "n = 5, min = 0, max = 25, bin = 10 bp");
        assert!(lines[2].starts_with("4 | "));
        assert_eq!(
            &lines[2][4..],
            format!("{}{}", " ".repeat(16), "#".repeat(32))
        );
        assert_eq!(lines[9], format!("0 | {}", "#".repeat(48)));
        assert!(lines[10].ends_with("+-------------------------------------------------"));
        assert!(lines[11].ends_with("30 bp"));
        assert_eq!(preview.matches('#').count(), 352);
        assert!(!preview.contains("<svg"));
    }

    #[test]
    fn minimum_reads_skips_small_files_and_renders_empty_svg() {
        let small = FileReport {
            file: "small.fa".to_string(),
            num_seqs: 2,
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: vec![[10, 2]],
            },
            ..FileReport::default()
        };
        let large = FileReport {
            file: "large.fa".to_string(),
            num_seqs: 3,
            read_lengths: ReadLengths {
                encoding: "sorted_rle".to_string(),
                values: vec![[10, 3]],
            },
            ..FileReport::default()
        };
        let files = vec![small, large];

        let svg = render_svg(&files, 10, None, 3).unwrap();
        assert!(svg.contains("Length distribution: large.fa"));
        assert!(!svg.contains("Length distribution: small.fa"));
        assert_eq!(svg.matches("Length distribution:").count(), 1);

        let empty = render_svg(&files[..1], 10, None, 3).unwrap();
        assert!(empty.contains("No files have at least 3 reads to plot"));
        assert!(!empty.contains("small.fa"));
        assert!(!empty.contains("fill-opacity=\"0.88\""));

        let preview = render_terminal(&files, 10, None, 3).unwrap();
        assert!(preview.contains("Length distribution: large.fa"));
        assert!(!preview.contains("Length distribution: small.fa"));

        let empty_preview = render_terminal(&files[..1], 10, None, 3).unwrap();
        assert_eq!(empty_preview, "No files have at least 3 reads to plot\n");
    }

    #[test]
    fn rejects_zero_bin_length() {
        assert!(render_svg(&[FileReport::default()], 0, None, 0).is_err());
        assert!(render_terminal(&[FileReport::default()], 0, None, 0).is_err());
        assert!(LengthRange::new(10, 5).is_none());
    }
}
