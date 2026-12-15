//! Detailed JSON statistics report shared by `stats` and `hist`.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};

use anyhow::{Context, Result, bail};
use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use serde::{Deserialize, Serialize};

pub const SCHEMA_VERSION: u32 = 1;
pub const READ_LENGTHS_ENCODING: &str = "sorted_rle";

#[derive(Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct StatsReport {
    pub schema_version: u32,
    pub generator: String,
    pub version: String,
    pub files: Vec<FileReport>,
}

impl Default for StatsReport {
    fn default() -> Self {
        Self {
            schema_version: SCHEMA_VERSION,
            generator: "fast".to_string(),
            version: env!("CARGO_PKG_VERSION").to_string(),
            files: Vec::new(),
        }
    }
}

impl StatsReport {
    pub fn new(files: Vec<FileReport>) -> Self {
        Self {
            files,
            ..Self::default()
        }
    }
}

#[derive(Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct FileReport {
    pub file: String,
    pub format: String,
    #[serde(rename = "type")]
    pub seq_type: String,
    pub num_seqs: u64,
    pub sum_len: u64,
    pub min_len: u64,
    pub avg_len: f64,
    pub max_len: u64,
    pub q1: f64,
    pub q2: f64,
    pub q3: f64,
    pub n50: u64,
    pub l50: u64,
    pub nx: BTreeMap<String, u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sum_gap: Option<u64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q20: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q30: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub avg_qual: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gc: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sum_n: Option<u64>,
    pub read_lengths: ReadLengths,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct ReadLengths {
    pub encoding: String,
    /// Sorted `[length, count]` pairs.  Together they reconstruct the length
    /// of every read while staying compact for large inputs.
    pub values: Vec<[u64; 2]>,
}

impl Default for ReadLengths {
    fn default() -> Self {
        Self {
            encoding: READ_LENGTHS_ENCODING.to_string(),
            values: Vec::new(),
        }
    }
}

/// Write a report as JSON.  `gzip` selects gzip framing (the caller may also
/// derive it from a `.gz`/`.gzip` suffix).  `path == "-"` writes to stdout.
pub fn write_report(path: &str, gzip: bool, report: &StatsReport) -> Result<()> {
    if path == "-" {
        let stdout = io::stdout();
        let writer = BufWriter::with_capacity(1 << 20, stdout.lock());
        write_json(writer, gzip, report)
    } else {
        let file = File::create(path).with_context(|| format!("failed to create {path}"))?;
        let writer = BufWriter::with_capacity(1 << 20, file);
        write_json(writer, gzip, report).with_context(|| format!("failed to write {path}"))
    }
}

fn write_json<W: Write>(writer: W, gzip: bool, report: &StatsReport) -> Result<()> {
    if gzip {
        let mut encoder = GzEncoder::new(writer, Compression::default());
        serde_json::to_writer(&mut encoder, report)
            .context("failed to serialize JSON statistics")?;
        encoder
            .write_all(b"\n")
            .context("failed to write JSON statistics")?;
        let mut writer = encoder.finish().context("failed to finish gzip output")?;
        writer.flush().context("failed to flush output")
    } else {
        let mut writer = writer;
        serde_json::to_writer(&mut writer, report)
            .context("failed to serialize JSON statistics")?;
        writer
            .write_all(b"\n")
            .context("failed to write JSON statistics")?;
        writer.flush().context("failed to flush output")
    }
}

/// Read a plain or gzip-compressed JSON report.  Compression is detected from
/// the gzip magic bytes, so the filename suffix is not significant.
pub fn read_report(path: &str) -> Result<StatsReport> {
    let raw: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path).with_context(|| format!("failed to open {path}"))?)
    };
    let mut reader = BufReader::with_capacity(1 << 20, raw);
    let gzip = {
        let buf = reader
            .fill_buf()
            .with_context(|| format!("failed to read {path}"))?;
        buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b
    };

    let report: StatsReport = if gzip {
        let decoder = MultiGzDecoder::new(reader);
        serde_json::from_reader(decoder)
            .with_context(|| format!("failed to parse gzip JSON from {path}"))?
    } else {
        serde_json::from_reader(reader)
            .with_context(|| format!("failed to parse JSON from {path}"))?
    };

    if report.schema_version != SCHEMA_VERSION {
        bail!(
            "unsupported schema_version {} in {path} (expected {SCHEMA_VERSION})",
            report.schema_version
        );
    }

    Ok(report)
}
