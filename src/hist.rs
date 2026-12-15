//! Read-length histogram and SVG rendering for `fast hist`.

use std::collections::BTreeMap;
use std::fmt::Write as _;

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

const PALETTE: [&str; 6] = [
    "#4c78a8", "#f58518", "#54a24b", "#e45756", "#72b7b2", "#b279a2",
];

#[derive(Clone, Debug, PartialEq, Eq)]
struct Bin {
    start: u64,
    end: u64,
    count: u64,
}

struct Panel<'a> {
    file: &'a FileReport,
    bin_length: u64,
    max_length: Option<u64>,
    included_count: u64,
    bins: Vec<Bin>,
}

impl<'a> Panel<'a> {
    fn new(file: &'a FileReport, bin_length: u64, max_length: Option<u64>) -> Result<Self> {
        let (bins, included_count) =
            bin_read_lengths(&file.read_lengths, bin_length, max_length)
                .with_context(|| format!("invalid read_lengths for {}", file.file))?;
        Ok(Self {
            file,
            bin_length,
            max_length,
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

    fn render(&self, svg: &mut String, top: f64, color: &str, plot_left: f64) {
        let plot_top = top + PLOT_TOP;
        let plot_bottom = plot_top + PLOT_HEIGHT;
        let plot_width = PLOT_RIGHT - plot_left;

        let title = if self.file.file.is_empty() {
            "Read length distribution".to_string()
        } else {
            format!("Length distribution: {}", self.file.file)
        };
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
        if let Some(max_length) = self.max_length {
            write!(
                subtitle,
                ", max length = {} bp, shown = {}/{} reads",
                format_u64(max_length),
                format_u64(self.included_count),
                format_u64(self.file.num_seqs),
            )
            .unwrap();
        }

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

/// Render one or more file summaries as a single SVG document.  Each file gets
/// its own panel with independent axes.
pub fn render_svg(
    files: &[FileReport],
    bin_length: u64,
    max_length: Option<u64>,
) -> Result<String> {
    if files.is_empty() {
        bail!("no file statistics to plot");
    }
    if bin_length == 0 {
        bail!("bin length must be at least 1");
    }
    if max_length == Some(0) {
        bail!("max length must be at least 1");
    }

    let panels: Vec<Panel<'_>> = files
        .iter()
        .map(|file| Panel::new(file, bin_length, max_length))
        .collect::<Result<_>>()?;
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

fn bin_read_lengths(
    lengths: &ReadLengths,
    bin_length: u64,
    max_length: Option<u64>,
) -> Result<(Vec<Bin>, u64)> {
    let encoding = lengths.encoding.trim();
    if !matches!(encoding, "" | "sorted_rle" | "rle" | "counts") {
        bail!("unsupported read_lengths encoding {encoding:?}");
    }

    let mut counts: BTreeMap<u64, u64> = BTreeMap::new();
    let mut included_count = 0u64;
    for &[len, count] in &lengths.values {
        if max_length.is_some_and(|max| len > max) {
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

fn nice_step_u64(value: u64, target_ticks: u64) -> u64 {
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

fn format_u64(value: u64) -> String {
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
    fn max_length_filters_histogram_counts() {
        let lengths = ReadLengths {
            encoding: "sorted_rle".to_string(),
            values: vec![[0, 1], [9, 2], [10, 3], [19, 1], [25, 4]],
        };
        assert_eq!(
            bin_read_lengths(&lengths, 10, Some(19)).unwrap(),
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

        let svg = render_svg(&[file], 10, None).unwrap();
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

        let svg = render_svg(&[file], 10, None).unwrap();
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
    fn rejects_zero_bin_length() {
        assert!(render_svg(&[FileReport::default()], 0, None).is_err());
        assert!(render_svg(&[FileReport::default()], 10, Some(0)).is_err());
    }
}
