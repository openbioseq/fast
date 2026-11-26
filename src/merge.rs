//! Merge (concatenate) FASTA/FASTQ inputs in command-line order.
//!
//! Inputs are streamed through the same parallel block reader / gzip decoder
//! used by `stats`.  A long list of small inputs is split into groups, and the
//! groups are merged concurrently into temporary files.  A writer consumes
//! completed groups in input order while later groups are still being merged,
//! so parallelism scales with the number of files instead of being limited to
//! the few blocks in one small gzip member.
//!
//! When the output name ends in `.gz` or `.gzip`, each group is compressed as
//! its own gzip member.  Concatenated gzip members form a valid gzip stream, so
//! the final append needs no second compression pass.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{self, BufWriter, Read, Write};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::mpsc::sync_channel;

use anyhow::{Context, Result, bail};
use flate2::Compression;
use flate2::write::GzEncoder;

use crate::parser::{Format, StreamConfig, stream_path};
use crate::util::is_broken_pipe;

const MIN_FILES_TO_GROUP: usize = 16;
const MAX_FILES_PER_GROUP: usize = 100;
const MAX_CONCURRENT_GROUPS: usize = 10;
const MAX_GROUP_INPUT_BYTES: u64 = 64 << 20;
const COPY_BUFFER_SIZE: usize = 1 << 20;

/// Merge files in command-line order.
///
/// `gzip_output` selects gzip framing for the final stream.  `temp_root` is the
/// preferred parent for temporary group files; the system temporary directory
/// is used as a fallback.
pub fn run(
    files: &[String],
    cfg: &StreamConfig,
    out: &mut (dyn Write + Send),
    gzip_output: bool,
    temp_root: &Path,
) -> Result<bool> {
    if should_group(files) {
        run_grouped(files, cfg, out, gzip_output, temp_root)
    } else {
        run_direct(files, cfg, out, gzip_output)
    }
}

#[derive(Debug)]
struct FormatMismatch;

impl std::fmt::Display for FormatMismatch {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("mixed FASTA and FASTQ inputs cannot be merged")
    }
}

impl std::error::Error for FormatMismatch {}

#[derive(Debug)]
struct OutputWrite;

impl std::fmt::Display for OutputWrite {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("failed to write merged output")
    }
}

impl std::error::Error for OutputWrite {}

fn run_direct(
    files: &[String],
    cfg: &StreamConfig,
    out: &mut (dyn Write + Send),
    gzip_output: bool,
) -> Result<bool> {
    if gzip_output {
        let mut encoder = GzEncoder::new(out, Compression::default());
        let failed = merge_files(files, cfg, &mut encoder)?;
        encoder
            .finish()
            .context("failed to finish gzip-compressed output")?;
        Ok(failed)
    } else {
        merge_files(files, cfg, out)
    }
}

fn merge_files<W: Write + ?Sized>(
    files: &[String],
    cfg: &StreamConfig,
    out: &mut W,
) -> Result<bool> {
    let mut expected: Option<Format> = None;
    let mut failed = false;

    for path in files {
        match merge_path(path, cfg, out, &mut expected) {
            Ok(_) => {}
            Err(e) => {
                if is_broken_pipe(&e) || e.downcast_ref::<OutputWrite>().is_some() {
                    return Err(e);
                }
                failed = true;
                eprintln!("fast merge: {path}: {e:#}");
                // A format mismatch makes all following output meaningless.
                if e.downcast_ref::<FormatMismatch>().is_some() {
                    break;
                }
            }
        }
    }

    Ok(failed)
}

fn merge_path<W: Write + ?Sized>(
    path: &str,
    cfg: &StreamConfig,
    out: &mut W,
    expected: &mut Option<Format>,
) -> Result<Option<Format>> {
    let mut file_format: Option<Format> = None;
    let mut last_byte: Option<u8> = None;

    stream_path(path, cfg, |body, format, _eof| {
        match file_format {
            None => {
                file_format = Some(format);
                if let Some(want) = *expected {
                    if want != format {
                        return Err(FormatMismatch.into());
                    }
                } else {
                    *expected = Some(format);
                }
            }
            Some(have) if have != format => {
                bail!(
                    "input format changed mid-file ({} -> {})",
                    have.label(),
                    format.label()
                );
            }
            _ => {}
        }

        write_output(out, body)?;
        if let Some(&b) = body.last() {
            last_byte = Some(b);
        }
        Ok(true)
    })?;

    if last_byte.is_some() && last_byte != Some(b'\n') {
        write_output(out, b"\n")?;
    }

    Ok(file_format)
}

fn write_output<W: Write + ?Sized>(out: &mut W, bytes: &[u8]) -> Result<()> {
    out.write_all(bytes)
        .map_err(|e| anyhow::Error::new(e).context(OutputWrite))
}

fn should_group(files: &[String]) -> bool {
    if files.len() < MIN_FILES_TO_GROUP
        || rayon::current_num_threads() <= 1
        || files.iter().any(|path| path == "-")
    {
        return false;
    }

    // Group only small inputs.  Missing paths still go through the grouped
    // path so that one bad file does not disable parallelism for the rest.
    files.iter().all(|path| {
        fs::metadata(path)
            .map(|meta| meta.len() <= MAX_GROUP_INPUT_BYTES)
            .unwrap_or(true)
    })
}

fn group_size(file_count: usize) -> usize {
    let threads = rayon::current_num_threads().max(1);
    let target_groups = threads.min(MAX_CONCURRENT_GROUPS).min(file_count).max(1);
    file_count
        .div_ceil(target_groups)
        .clamp(1, MAX_FILES_PER_GROUP)
}

struct GroupResult {
    path: PathBuf,
    first_input: String,
    format: Option<Format>,
    failed: bool,
    fatal: Option<(String, anyhow::Error)>,
    usable: bool,
}

fn run_grouped(
    files: &[String],
    cfg: &StreamConfig,
    out: &mut (dyn Write + Send),
    gzip_output: bool,
    temp_root: &Path,
) -> Result<bool> {
    let temp = TempDir::new(temp_root)?;
    let group_size = group_size(files.len());
    let groups: Vec<&[String]> = files.chunks(group_size).collect();
    let concurrency = rayon::current_num_threads()
        .clamp(1, MAX_CONCURRENT_GROUPS)
        .min(groups.len().max(1));
    let threads_per_file = (rayon::current_num_threads().max(1) / concurrency).max(1);
    let group_cfg = cfg.with_thread_budget(threads_per_file);
    let total_groups = groups.len();
    let next_group = AtomicUsize::new(0);
    let (result_tx, result_rx) = sync_channel::<(usize, Result<GroupResult>)>(concurrency);
    let mut expected: Option<Format> = None;
    let mut failed = false;

    std::thread::scope(|scope| -> Result<()> {
        for _ in 0..concurrency {
            let result_tx = result_tx.clone();
            let groups = &groups;
            let next_group = &next_group;
            let temp_path = &temp.path;
            let group_cfg = &group_cfg;

            scope.spawn(move || {
                loop {
                    let index = next_group.fetch_add(1, Ordering::Relaxed);
                    let Some(group) = groups.get(index) else {
                        break;
                    };

                    let output = temp_path.join(format!("group-{index}.tmp"));
                    let first_input = group.first().cloned().unwrap_or_default();
                    let result = catch_unwind(AssertUnwindSafe(|| {
                        merge_group(group, group_cfg, gzip_output, output, first_input)
                    }))
                    .unwrap_or_else(|_| Err(anyhow::anyhow!("merge worker panicked")));

                    if result_tx.send((index, result)).is_err() {
                        break;
                    }
                }
            });
        }

        drop(result_tx);
        let mut ready: BTreeMap<usize, Result<GroupResult>> = BTreeMap::new();
        let mut consumed = 0;

        while consumed < total_groups {
            let (index, result) = result_rx
                .recv()
                .context("merge workers stopped before producing every group")?;
            ready.insert(index, result);

            while let Some(result) = ready.remove(&consumed) {
                let group = result?;

                if let Some(fmt) = group.format {
                    match expected {
                        Some(want) if want != fmt => {
                            eprintln!("fast merge: {}: {FormatMismatch}", group.first_input);
                            failed = true;
                            return Ok(());
                        }
                        None => expected = Some(fmt),
                        _ => {}
                    }
                }

                if group.usable {
                    append_group(&group.path, out)?;
                    let _ = fs::remove_file(&group.path);
                }

                failed |= group.failed;
                if let Some((path, error)) = group.fatal {
                    eprintln!("fast merge: {path}: {error:#}");
                    failed = true;
                    return Ok(());
                }

                consumed += 1;
            }
        }

        Ok(())
    })?;

    Ok(failed)
}

fn merge_group(
    files: &[String],
    cfg: &StreamConfig,
    gzip_output: bool,
    output: PathBuf,
    first_input: String,
) -> Result<GroupResult> {
    let file = File::create(&output)
        .with_context(|| format!("failed to create temporary file {}", output.display()))?;
    let mut writer = TempWriter::new(file, gzip_output);
    let mut expected: Option<Format> = None;
    let mut failed = false;
    let mut fatal = None;
    let mut usable = true;

    for path in files {
        match merge_path(path, cfg, &mut writer, &mut expected) {
            Ok(_) => {}
            Err(e) if is_broken_pipe(&e) => {
                fatal = Some((path.clone(), e));
                usable = false;
                break;
            }
            Err(e) if e.downcast_ref::<OutputWrite>().is_some() => {
                fatal = Some((path.clone(), e));
                usable = false;
                break;
            }
            Err(e) => {
                failed = true;
                if e.downcast_ref::<FormatMismatch>().is_some() {
                    fatal = Some((path.clone(), e));
                    break;
                }
                eprintln!("fast merge: {path}: {e:#}");
            }
        }
    }

    if usable && let Err(e) = writer.finish() {
        usable = false;
        fatal = Some((
            first_input.clone(),
            anyhow::Error::new(e).context("failed to finish temporary output"),
        ));
    }

    Ok(GroupResult {
        path: output,
        first_input,
        format: expected,
        failed,
        fatal,
        usable,
    })
}

fn append_group(path: &Path, out: &mut (dyn Write + Send)) -> Result<()> {
    let mut file =
        File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut buf = vec![0u8; COPY_BUFFER_SIZE];

    loop {
        let n = file
            .read(&mut buf)
            .with_context(|| format!("failed to read {}", path.display()))?;
        if n == 0 {
            break;
        }
        write_output(out, &buf[..n])?;
    }

    Ok(())
}

enum TempWriter {
    Plain(BufWriter<File>),
    Gzip(Box<GzEncoder<BufWriter<File>>>),
}

impl TempWriter {
    fn new(file: File, gzip: bool) -> Self {
        let writer = BufWriter::with_capacity(COPY_BUFFER_SIZE, file);
        if gzip {
            Self::Gzip(Box::new(GzEncoder::new(writer, Compression::default())))
        } else {
            Self::Plain(writer)
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut writer) => writer.flush(),
            Self::Gzip(encoder) => {
                let mut writer = (*encoder).finish()?;
                writer.flush()
            }
        }
    }
}

impl Write for TempWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(writer) => writer.write(buf),
            Self::Gzip(writer) => writer.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(writer) => writer.flush(),
            Self::Gzip(writer) => writer.flush(),
        }
    }
}

static TEMP_SEQUENCE: AtomicU64 = AtomicU64::new(0);

struct TempDir {
    path: PathBuf,
}

impl TempDir {
    fn new(preferred: &Path) -> Result<Self> {
        if let Ok(dir) = Self::create(preferred) {
            return Ok(dir);
        }

        let fallback = std::env::temp_dir();
        Self::create(&fallback).context("failed to create a temporary directory for merge groups")
    }

    fn create(base: &Path) -> io::Result<Self> {
        for _ in 0..100 {
            let id = TEMP_SEQUENCE.fetch_add(1, Ordering::Relaxed);
            let path = base.join(format!(".fast-merge-{}-{id}", std::process::id()));
            match fs::create_dir(&path) {
                Ok(()) => return Ok(Self { path }),
                Err(e) if e.kind() == io::ErrorKind::AlreadyExists => {}
                Err(e) => return Err(e),
            }
        }

        Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            "could not allocate a unique temporary directory",
        ))
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.path);
    }
}
