//! Split FASTA/FASTQ inputs by record count or number of output files.
//!
//! Every input block is cut into record-aligned chunks that are scanned in
//! parallel.  Records are assigned to output parts by their global position;
//! parts touched by the same block are then written in parallel.  The shared
//! streaming reader keeps memory bounded, and gzip inputs use the existing
//! parallel decoder.

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;

use anyhow::{Context, Result, bail};
use flate2::Compression;
use flate2::write::GzEncoder;
use memchr::memmem;
use rayon::prelude::*;

use crate::parser::{Format, StreamConfig, fastq_record_end_at, plan_chunks, stream_path};

const OUTPUT_BUFFER_SIZE: usize = 256 << 10;
const MAX_CONCURRENT_OUTPUTS: usize = 64;

#[derive(Clone, Copy, Debug)]
pub enum Mode {
    /// At most this many records in each output file.
    ByRecords(u64),
    /// Split each input into this many files, as evenly as possible.
    ByParts(u64),
}

/// Split every input according to `mode`.
pub fn run(
    files: &[String],
    mode: Mode,
    out_dir: &Path,
    prefix: Option<&str>,
    cfg: &StreamConfig,
) -> Result<bool> {
    match mode {
        Mode::ByRecords(0) | Mode::ByParts(0) => bail!("split size must be at least 1"),
        _ => {}
    }

    fs::create_dir_all(out_dir)
        .with_context(|| format!("failed to create output directory {}", out_dir.display()))?;

    let mut failed = false;
    for path in files {
        let naming = Naming::new(path, out_dir, prefix, is_gzip_input(path));
        if let Err(e) = split_path(path, mode, naming, cfg) {
            failed = true;
            eprintln!("fast split: {path}: {e:#}");
        }
    }

    Ok(failed)
}

fn split_path(path: &str, mode: Mode, naming: Naming, cfg: &StreamConfig) -> Result<()> {
    let (partition, expected_records) = match mode {
        Mode::ByRecords(records_per_file) => (Partition::ByRecords(records_per_file), None),
        Mode::ByParts(parts) => {
            if path == "-" {
                bail!("--parts requires a seekable input file; use --num for stdin");
            }
            let total = count_path(path, cfg)?;
            if total == 0 {
                return Ok(());
            }
            (Partition::ByParts(part_ends(total, parts)), Some(total))
        }
    };

    let mut state = SplitState::new(partition);
    stream_path(path, cfg, |body, format, eof| {
        state.write_block(body, format, eof, &naming)?;
        Ok(true)
    })?;

    if let Some(expected) = expected_records
        && state.next_record != expected
    {
        bail!(
            "input changed between the counting and splitting passes ({} records counted, {} read)",
            expected,
            state.next_record
        );
    }
    state.finish()
}

fn count_path(path: &str, cfg: &StreamConfig) -> Result<u64> {
    let mut total = 0u64;
    stream_path(path, cfg, |body, format, eof| {
        total = total
            .checked_add(record_ranges(body, format, eof)?.len() as u64)
            .context("record count overflowed u64")?;
        Ok(true)
    })?;
    Ok(total)
}

/// Cumulative record boundaries for `parts` files.  The remainder is assigned
/// to the last files, so 100 records in 3 parts become 33, 33 and 34.
fn part_ends(total: u64, requested_parts: u64) -> Vec<u64> {
    let parts = requested_parts.min(total);
    if parts == 0 {
        return Vec::new();
    }

    let base = total / parts;
    let larger = total % parts;
    let first_size = base;
    let later_size = base + 1;
    let first_count = parts - larger;

    let mut ends = Vec::with_capacity(parts as usize);
    let mut end = 0u64;
    for _ in 0..first_count {
        end += first_size;
        ends.push(end);
    }
    for _ in first_count..parts {
        end += later_size;
        ends.push(end);
    }
    ends
}

struct Naming {
    out_dir: PathBuf,
    prefix: String,
    source_ext: Option<String>,
    gzip: bool,
}

impl Naming {
    fn new(path: &str, out_dir: &Path, prefix: Option<&str>, gzip: bool) -> Self {
        let (default_prefix, source_ext) = source_stem_and_ext(path);
        Self {
            out_dir: out_dir.to_path_buf(),
            prefix: prefix
                .filter(|p| !p.is_empty())
                .map(str::to_owned)
                .unwrap_or(default_prefix),
            source_ext,
            gzip,
        }
    }

    fn output_path(&self, format: Format, part: u64) -> PathBuf {
        let ext = self.output_extension(format);
        let mut name = format!("{}.part_{:03}.{ext}", self.prefix, part + 1);
        if self.gzip {
            name.push_str(".gz");
        }
        self.out_dir.join(name)
    }

    fn output_extension(&self, format: Format) -> &str {
        let source_ext = self.source_ext.as_deref();
        match format {
            Format::Fasta => match source_ext {
                Some(ext @ ("fa" | "fasta" | "fas" | "fna")) => ext,
                _ => "fa",
            },
            Format::Fastq => match source_ext {
                Some(ext @ ("fq" | "fastq")) => ext,
                _ => "fq",
            },
        }
    }
}

fn source_stem_and_ext(path: &str) -> (String, Option<String>) {
    if path == "-" {
        return ("stdin".to_string(), None);
    }

    let name = Path::new(path)
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string());
    let lower = name.to_ascii_lowercase();
    let uncompressed = lower
        .strip_suffix(".gz")
        .or_else(|| lower.strip_suffix(".gzip"))
        .unwrap_or(&lower);

    let base = &name[..uncompressed.len()];
    let base_path = Path::new(base);
    let stem = base_path
        .file_stem()
        .map(|stem| stem.to_string_lossy().into_owned())
        .unwrap_or_else(|| base.to_string());
    let ext = base_path
        .extension()
        .map(|ext| ext.to_string_lossy().to_ascii_lowercase());
    (stem, ext)
}

fn is_gzip_input(path: &str) -> bool {
    if path == "-" {
        return false;
    }

    let Ok(mut file) = File::open(path) else {
        return false;
    };
    let mut magic = [0u8; 2];
    file.read_exact(&mut magic).is_ok() && magic == [0x1f, 0x8b]
}

enum Partition {
    ByRecords(u64),
    ByParts(Vec<u64>),
}

impl Partition {
    fn part_of(&self, record_index: u64) -> u64 {
        match self {
            Self::ByRecords(records_per_file) => record_index / records_per_file,
            Self::ByParts(ends) => ends.partition_point(|&end| end <= record_index) as u64,
        }
    }
}

struct SplitState {
    partition: Partition,
    next_record: u64,
    format: Option<Format>,
    writers: HashMap<u64, Mutex<PartWriter>>,
}

impl SplitState {
    fn new(partition: Partition) -> Self {
        Self {
            partition,
            next_record: 0,
            format: None,
            writers: HashMap::new(),
        }
    }

    fn write_block(
        &mut self,
        body: &[u8],
        format: Format,
        eof: bool,
        naming: &Naming,
    ) -> Result<()> {
        match self.format {
            Some(have) if have != format => bail!(
                "input format changed mid-file ({} -> {})",
                have.label(),
                format.label()
            ),
            None => self.format = Some(format),
            _ => {}
        }

        let ranges = record_ranges(body, format, eof)?;
        let mut groups: Vec<WriteGroup> = Vec::new();
        let mut record_index = self.next_record;

        for (start, end) in ranges {
            let part = self.partition.part_of(record_index);
            if let Some(last) = groups.last_mut()
                && last.part == part
            {
                last.end = end;
            } else {
                groups.push(WriteGroup { part, start, end });
            }

            record_index = record_index
                .checked_add(1)
                .context("record count overflowed u64")?;
        }
        self.next_record = record_index;

        if groups.is_empty() {
            return Ok(());
        }

        let next_part = self.partition.part_of(self.next_record);
        let concurrent_outputs = rayon::current_num_threads()
            .saturating_mul(2)
            .clamp(1, MAX_CONCURRENT_OUTPUTS);

        // Keep the number of simultaneously open part files bounded even when
        // the requested part size is very small relative to the block size.
        for batch in groups.chunks(concurrent_outputs) {
            for group in batch {
                if !self.writers.contains_key(&group.part) {
                    let path = naming.output_path(format, group.part);
                    let writer = PartWriter::create(&path, naming.gzip)?;
                    self.writers.insert(group.part, Mutex::new(writer));
                }
            }

            let writers = &self.writers;
            batch.par_iter().try_for_each(|group| -> Result<()> {
                let mut writer = writers
                    .get(&group.part)
                    .expect("output writer was created above")
                    .lock()
                    .expect("output writer lock poisoned");
                writer.write_all(&body[group.start..group.end])
            })?;

            self.finish_before(next_part)?;
        }

        Ok(())
    }

    fn finish_before(&mut self, part: u64) -> Result<()> {
        let completed: Vec<u64> = self
            .writers
            .keys()
            .copied()
            .filter(|&current| current < part)
            .collect();

        for part in completed {
            if let Some(writer) = self.writers.remove(&part) {
                writer
                    .into_inner()
                    .expect("output writer lock poisoned")
                    .finish()?;
            }
        }
        Ok(())
    }

    fn finish(self) -> Result<()> {
        for (_, writer) in self.writers {
            writer
                .into_inner()
                .expect("output writer lock poisoned")
                .finish()?;
        }
        Ok(())
    }
}

struct WriteGroup {
    part: u64,
    start: usize,
    end: usize,
}

fn record_ranges(body: &[u8], format: Format, eof: bool) -> Result<Vec<(usize, usize)>> {
    if body.is_empty() {
        return Ok(Vec::new());
    }

    let chunks: Vec<Result<Vec<(usize, usize)>>> = plan_chunks(body, format)
        .par_iter()
        .map(|&(chunk_start, chunk_end)| {
            let final_chunk = eof && chunk_end == body.len();
            record_ranges_in_chunk(&body[chunk_start..chunk_end], format, final_chunk)
                .map(|ranges| {
                    ranges
                        .into_iter()
                        .map(|(start, end)| (chunk_start + start, chunk_start + end))
                        .collect()
                })
                .with_context(|| format!("records in byte range {chunk_start}..{chunk_end}"))
        })
        .collect();

    let mut ranges = Vec::new();
    for chunk in chunks {
        ranges.extend(chunk?);
    }
    Ok(ranges)
}

fn record_ranges_in_chunk(
    data: &[u8],
    format: Format,
    final_chunk: bool,
) -> Result<Vec<(usize, usize)>> {
    if data.is_empty() {
        return Ok(Vec::new());
    }

    match format {
        Format::Fasta => {
            let mut starts = Vec::new();
            starts.push(0usize);
            starts.extend(memmem::find_iter(data, b"\n>").map(|pos| pos + 1));

            Ok(starts
                .iter()
                .enumerate()
                .map(|(i, &start)| (start, starts.get(i + 1).copied().unwrap_or(data.len())))
                .collect())
        }
        Format::Fastq => {
            let mut ranges = Vec::new();
            let mut pos = 0usize;

            while pos < data.len() {
                let end = match fastq_record_end_at(data, pos) {
                    Some(end) if end > pos => end,
                    _ if final_chunk => data.len(),
                    _ => bail!("incomplete FASTQ record at byte offset {pos}"),
                };
                ranges.push((pos, end));
                pos = end;
            }

            Ok(ranges)
        }
    }
}

enum PartWriter {
    Plain(BufWriter<File>),
    Gzip(Box<GzEncoder<BufWriter<File>>>),
}

impl PartWriter {
    fn create(path: &Path, gzip: bool) -> Result<Self> {
        if let Some(parent) = path.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }

        let file =
            File::create(path).with_context(|| format!("failed to create {}", path.display()))?;
        let writer = BufWriter::with_capacity(OUTPUT_BUFFER_SIZE, file);
        if gzip {
            Ok(Self::Gzip(Box::new(GzEncoder::new(
                writer,
                Compression::default(),
            ))))
        } else {
            Ok(Self::Plain(writer))
        }
    }

    fn write_all(&mut self, bytes: &[u8]) -> Result<()> {
        match self {
            Self::Plain(writer) => writer.write_all(bytes).context("failed to write output"),
            Self::Gzip(writer) => writer
                .write_all(bytes)
                .context("failed to write gzip output"),
        }
    }

    fn finish(self) -> Result<()> {
        match self {
            Self::Plain(mut writer) => writer.flush().context("failed to flush output"),
            Self::Gzip(writer) => {
                let mut writer = writer.finish().context("failed to finish gzip output")?;
                writer.flush().context("failed to flush gzip output")
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splits_fasta_records_by_count() {
        let body = b">a\nAC\n>b\nGT\n>c\nAA\n";
        assert_eq!(
            record_ranges(body, Format::Fasta, true).unwrap(),
            vec![(0, 6), (6, 12), (12, 18)]
        );
    }

    #[test]
    fn splits_wrapped_fastq_records_by_count() {
        let body = b"@a\nAC\nGT\n+\nII\nII\n@b\nAA\n+\nII\n";
        assert_eq!(
            record_ranges(body, Format::Fastq, true).unwrap(),
            vec![(0, 17), (17, 28)]
        );
    }

    #[test]
    fn output_names_strip_compound_extensions() {
        let naming = Naming::new("reads.fastq.gz", Path::new("out"), None, true);
        assert_eq!(
            naming.output_path(Format::Fastq, 1),
            PathBuf::from("out/reads.part_002.fastq.gz")
        );
    }

    #[test]
    fn part_boundaries_put_the_remainder_in_the_last_files() {
        assert_eq!(part_ends(100, 3), vec![33, 66, 100]);
        assert_eq!(part_ends(10, 3), vec![3, 6, 10]);
        assert_eq!(part_ends(5, 2), vec![2, 5]);
        assert_eq!(part_ends(2, 3), vec![1, 2]);
        assert_eq!(part_ends(1, 3), vec![1]);
    }
}
