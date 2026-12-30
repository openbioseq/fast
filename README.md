# fast

`fast` is a high-performance command-line toolkit for everyday FASTA/FASTQ
processing. It provides eight subcommands:

- `stats` — summary statistics compatible with `seqkit stats` conventions
- `hist` — interactive read-length histogram TUI and optional SVG plots
- `fa2fq` / `fq2fa` — FASTQ/FASTA conversion
- `merge` — concatenate FASTA/FASTQ files
- `head` — print the first N records
- `sample` — reproducible random sampling
- `split` — split files by record count or number of parts

## Why fast

- **Multi-core by default.** Work is parallelized across files, data chunks,
  and gzip/BGZF decompression.
- **Bounded memory.** Input is processed as a stream, so memory use stays
  roughly constant even for files much larger than RAM.
- **Built for sequencing data.** Plain, gzip, and BGZF inputs are supported,
  along with multi-line (wrapped) FASTA/FASTQ records.
- **Pipeline friendly.** Reads from stdin and writes to stdout; most commands
  preserve original record order and content.
- **Practical compatibility.** `fast stats` follows `seqkit stats` definitions
  and column ordering, making migration straightforward.

## Installation

### Pre-built binaries

Tagged releases provide binaries for:

- Linux x86_64 (glibc 2.17+)
- macOS arm64 and x86_64
- Windows x86_64

### From source

Build with a recent Rust toolchain (edition 2024):

```bash
cargo build --release
# binary: target/release/fast

cargo install --path .
```

## Quick start

```bash
# Summary statistics
fast stats reads.fq.gz
fast stats -a -T reads.fq.gz assembly.fa

# Detailed JSON report and read-length histogram
fast stats -a -o stats.json.gz reads.fq.gz
fast hist -b 10 -o length_hist.svg stats.json.gz

# Convert formats
fast fq2fa reads.fq.gz -o reads.fa
fast fa2fq -q I assembly.fa -o assembly.fq

# Common operations
fast head -n 1000 reads.fq.gz > first1k.fq
fast sample -s 0.1 --seed 42 reads.fq.gz > subsample.fq
fast split -n 200K -O parts reads.fq.gz
fast merge part1.fq.gz part2.fq.gz -o merged.fq.gz
```

Run `fast --help` or `fast <command> --help` for the complete option list.

## Input and output

- FASTA and FASTQ are detected automatically; both single-line and wrapped
  records are supported.
- Input may be plain text, gzip, or BGZF. Use `-` (or omit input files) to read
  from stdin.
- Output goes to stdout unless `-o` is given. `-o -` also writes to stdout.
- Output files ending in `.gz` or `.gzip` are compressed automatically for
  `stats` JSON and `merge`. `split` preserves gzip input compression; other
  commands write plain text.
- `merge` requires all inputs to use the same format and skips empty files.

## Global options

Global options may be placed before or after the subcommand.

| Option | Description | Default |
| --- | --- | --- |
| `-t, --threads <N>` | Number of worker threads | All logical CPUs |
| `-B, --block-size <SIZE>` | Streaming block size, e.g. `8M`, `16M`, `32M` | `16M` |
| `--read-threads <N>` | Plain-file read concurrency (`0` = sequential) | Automatic |
| `-v, --verbose` | Print read throughput to stderr every 5 seconds | Off |

For most workloads, the defaults are optimal. Lower `--read-threads` only if
concurrent reads cause excessive seeking on a spinning disk.

## Commands

### `fast stats`

Print summary statistics for one or more FASTA/FASTQ files.

```text
fast stats [OPTIONS] [FILE]...
```

| Option | Description |
| --- | --- |
| `-a, --all` | Add quartiles, gaps, `N50_num`, quality metrics, GC, and N counts |
| `-T, --tabular` | Print aligned, tab-separated output |
| `-b, --basename` | Show only file basenames |
| `-N, --N <LIST>` | Add Nx columns, e.g. `-N 10,75,90` |
| `--phred-offset <33\|64>` | FASTQ quality offset (default: `33`) |
| `-G, --gap-letters <CHARS>` | Gap characters for `sum_gap` (default: `- .`) |
| `-o, --json <FILE>` | Write detailed JSON; `.gz`/`.gzip` compresses; `-` for stdout |
| `--gzip` | Force gzip compression for JSON output |

Default columns are `file`, `format`, `type`, `num_seqs`, `sum_len`, `min_len`,
`avg_len`, `max_len`, and `N50`, followed by any requested Nx columns.

With `-a`, the output also includes `Q1`, `Q2`, `Q3`, `sum_gap`, `N50_num`,
`Q20(%)`, `Q30(%)`, `AvgQual`, `GC(%)`, and `sum_n`.

- `N50_num` is the number of sequences needed to reach N50.
- `sum_gap` counts the configured gap characters.
- `sum_n` counts `N/n` for nucleotide sequences and `X/x` for protein sequences.
- Quality metrics are `0` for FASTA input.

The JSON report includes both summary statistics and the full per-read length
distribution, which can be passed directly to `fast hist`. When `-o FILE` is
used, the summary table is still printed to stdout; use `-o -` to emit only JSON.

```bash
# Detailed table with extra Nx columns
fast stats -a -T -N 10,75,90 reads.fq.gz

# JSON only
fast stats -a -o - reads.fq.gz

# Multi-file processing (output follows input order)
fast stats -a -T sample1.fq.gz sample2.fq.gz sample3.fa
```

### `fast hist`

Explore read-length distributions from one or more `stats` JSON reports in an
interactive Ratatui TUI, or write the full plot as SVG with `-o`.

```bash
# Open the interactive TUI
fast hist -b 10 stats.json.gz

# Start the TUI with an initial range
fast hist -b 20 -r 100-300 stats.json.gz

# Write SVG instead of opening the TUI
fast hist -b 10 -o length_hist.svg stats.json.gz

# Include reads up to 300 bp
fast hist -b 10 -r 300 -o length_hist.svg stats.json.gz

# Include only reads between 100 and 300 bp (inclusive)
fast hist -b 10 -r 100-300 -o length_hist.svg stats.json.gz

# Include only reads at least 1000 bp
fast hist -b 10 -r 1000- -o length_hist.svg stats.json.gz

# Skip files with fewer than 1000 included reads
fast hist -b 10 -n 1000 -o length_hist.svg stats.json.gz

# Multiple inputs are combined into one TUI or SVG document
fast hist -b 20 -o combined.svg sample1.json.gz sample2.json.gz
```

In the interactive TUI:

- The top title shows the selected file metadata (`n`, `min`, `max`, `N50`,
  `shown`); the X and Y axes scale to the chart size and current data.
- The one-line control bar contains `Bin`, `Range`, `Min`, and `Skipped`.
  `Tab` / `Shift+Tab` moves between them.
- `↑`/`↓` or `←`/`→` switches between files in the report.
- Type digits (and `-` for the length range) to edit the focused field; changes
  are rendered immediately.
- `Skipped[show]` / `Skipped[hide]` toggles whether files below `Min` remain in
  the left file list; press `Space` or `Enter` while focused.
- `Backspace` deletes, `c` clears the focused field, and `q`/`Esc` quits.

The length range uses the same syntax as `--range`: `N` means `<= N`,
`START-END` is inclusive, `N-` means `>= N`, and an empty value includes all
lengths. `Min reads` mirrors `--min-reads`: files with fewer included reads than
the threshold show a skipped message instead of a histogram.

Options:

| Option | Description | Default |
| --- | --- | --- |
| `-b, --bin-length <LEN>` | Initial histogram bin width in bases | `10` |
| `-r, --range <RANGE>` | Initial range: `N`: `<= N`; `START-END`: inclusive; `N-`: `>= N` | All lengths |
| `-n, --min-reads <N>` | Skip files with fewer included reads | `0` (no minimum) |
| `-o, --out-file <FILE>` | Write SVG instead of opening the TUI (`-` for stdout) | Interactive TUI |

Plain and gzip-compressed JSON are both accepted, including from stdin.
When stdin or stdout is not a terminal, or when the report is read from stdin,
`hist` falls back to a compact static terminal chart instead of opening the
TUI. With `-o FILE`, the SVG is written to `FILE` and the static preview is
printed to stdout. With `-o -`, only the SVG is written to stdout.

Each bin covers `[floor(length / b) * b, ... + b)`. `--min-reads` counts the
reads remaining after `--range` filtering; SVG output omits files below the
threshold, and the TUI shows them as skipped. If every file is skipped, a
no-data message is printed and a valid no-data SVG is written when `-o` is
used.

### `fast fa2fq`

Convert FASTA to FASTQ. Multi-line FASTA sequences are joined into a single
sequence line with a matching quality line.

```bash
fast fa2fq assembly.fa -o assembly.fq
fast fa2fq -q '#' assembly.fa -o assembly.fq
```

`-q, --qual <CHAR>` sets the quality character (default `I`, Phred 40).

### `fast fq2fa`

Convert FASTQ to FASTA. Sequences are written on one line without wrapping.

```bash
fast fq2fa reads.fq.gz -o reads.fa
```

### `fast merge`

Concatenate FASTA or FASTQ files in command-line order.

```bash
fast merge part1.fa.gz part2.fa.gz -o all.fa
fast merge lane1.fq.gz lane2.fq.gz -o all.fq.gz
```

All inputs must be the same format. Empty files are skipped. When the output
name ends in `.gz` or `.gzip`, the result is gzip-compressed. A progress bar is
shown when stderr is a terminal.

### `fast head`

Print the first N records across all input files, then stop reading.

```bash
fast head -n 1000 reads.fq.gz > first1k.fq
fast head -n 20 -o first20.fa assembly.fa
```

`-n, --num <N>` defaults to `10`. The original record bytes are preserved.

### `fast sample`

Randomly sample a proportion of records while preserving input order.

```bash
fast sample -s 0.1 --seed 42 reads.fq.gz > subsample.fq
fast sample -s 0.25 -o sub.fa assembly.fa
```

`-s, --proportion <FLOAT>` must be between `0` and `1`. `--seed` defaults to
`11`. For regular files, the output contains exactly
`round(total_records * proportion)` records. For stdin, a single-pass
approximation is used. The same input, proportion, and seed produce the same
sample regardless of thread count.

### `fast split`

Split each input by record count or by number of output parts.

```bash
# 200,000 records per output file
fast split -n 200K reads.fq.gz

# Split into 3 roughly equal files
fast split -p 3 assembly.fa

# Choose output directory and filename prefix
fast split -n 200,000 -O parts -P chunk reads.fq.gz
```

| Option | Description | Default |
| --- | --- | --- |
| `-n, --num <N>` | Records per output file | — |
| `-p, --parts <N>` | Number of output files | — |
| `-O, --out-dir <DIR>` | Output directory | `.` |
| `-P, --prefix <PREFIX>` | Output filename prefix | Input file stem |

Exactly one of `-n` or `-p` is required. Record counts accept plain numbers,
comma separators, and case-insensitive `K/M/G/T` units. Output names follow
`{prefix}.part_001.fq` (or `.fa`), with `.gz` retained for gzip input. Records
are never split across files.

`-P/--prefix` can only be used with a single input file. `-p` produces files as
evenly as possible and requires a seekable input file; use `-n` for stdin.

## Performance

Benchmarks below use 20 vCPUs (Intel i9-10900X) on Linux, warm page cache,
output redirected to `/dev/null`, default block size (`16M`), 20 threads, and
the best of 2–3 runs. Times are wall-clock seconds; lower is better.

### Statistics

FASTQ: 951 MB, 2.4 million reads, 100–300 bp. FASTA: 546 MB, 220,000 sequences,
50–5000 bp.

| Dataset | Command | `fast` | `seqkit` | Speedup |
| --- | --- | ---: | ---: | ---: |
| FASTQ | `stats -T` | **0.24 s** | 0.77 s | **3.2×** |
| FASTQ | `stats -a -T` | **0.36 s** | 3.60 s | **10×** |
| FASTA | `stats -T` | **0.13 s** | 0.22 s | **1.7×** |
| FASTA | `stats -a -T` | **0.18 s** | 1.38 s | **7.7×** |

Peak memory was about 46 MB for FASTQ and 37 MB for FASTA. On the compressed
FASTQ dataset (534 MB gzip, 951 MB uncompressed), `fast stats -T` took
**2.16 s** for a standard gzip stream and **0.38 s** for BGZF, versus 5.3 s for
`seqkit stats -T`, with about 62 MB peak memory.

### Common operations

Warm-cache datasets: 537 MB FASTQ (1.5 million reads), 190 MB FASTA (1 million
sequences), and 296 MB gzip-compressed FASTQ. Comparisons use `seqkit` where
available; `merge` is compared with `cat`.

| Operation | `fast` | Reference |
| --- | ---: | ---: |
| `head -n 1000000` (FASTQ) | **0.06 s** | 0.35 s |
| `fq2fa` (FASTQ) | **0.16 s** | 0.48 s |
| `fa2fq` (FASTA) | **0.08 s** | — |
| `merge` (537 MB + 537 MB) | **0.16 s** | 0.13 s (`cat`) |
| `head -n 1000000` (gzip FASTQ) | **0.94 s** | 1.84 s |
| `fq2fa` (gzip FASTQ) | **1.28 s** | 2.74 s |

### Many small gzip files

For 1,000 gzip-compressed FASTA files of about 2.5 MiB each (about 3.3 GiB
uncompressed), parallel merging completed in **3.8 s** for uncompressed output
and **12.7 s** for gzip output, with about 280 MB peak memory. This is roughly
4× and 11× faster than the earlier single-stream merge path.

### Scaling and bottlenecks

- On the 951 MB FASTQ statistics workload, `stats -T` took 0.51 s with 1 thread,
  0.20 s with 4 or 8 threads, and 0.24 s with 20 threads. Beyond a few cores,
  memory bandwidth often limits further gains.
- Memory use does not grow with input size. Peak RSS was 37–62 MB for `stats`
  and about 280 MB for parallel many-file `merge`. Exceptionally long records or
  many concurrent gzip inputs can increase peak usage.
- On cold storage, wall-clock time is limited by disk throughput. In a cold-cache
  test on a ~216 MB/s disk, both `seqkit` and `fast` took 4.37 s, showing that
  CPU speed no longer matters once the storage limit is reached.
- BGZF gains the most from parallel decompression. Standard gzip streams also
  use parallel decoding when their structure allows it.

## Development

`fast` was developed with substantial AI assistance using the Codex coding
agent and the DeepSeek V4.1 Flash model.
