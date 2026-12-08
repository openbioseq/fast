use std::fs;
use std::io::{Read, Write};
use std::path::PathBuf;
use std::process::{Command, Stdio};

use flate2::Compression;
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;

fn bin() -> &'static str {
    env!("CARGO_BIN_EXE_fast")
}

fn tempdir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fast-cli-{}-{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn processes_multiple_files_in_input_order() {
    let dir = tempdir("multi");

    fs::write(dir.join("a.fa"), ">a1\nACGT\n>a2\nACGTAC\n").unwrap();
    fs::write(dir.join("b.fa"), ">b1\nAAAA\n").unwrap();
    fs::write(dir.join("c.fq"), "@r1\nACGT\n+\nIIII\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["stats", "-T", "a.fa", "b.fa", "c.fq"])
        .output()
        .unwrap();

    assert!(out.status.success());

    let text = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 4);

    // Header plus one row per input file, in the same order as the arguments.
    let fields =
        |line: &str| -> Vec<String> { line.split('\t').map(|f| f.trim().to_string()).collect() };
    assert!(
        lines[1].starts_with("a.fa")
            && fields(lines[1])[1..8].join(" ") == "FASTA DNA 2 10 4 5.0 6"
    );
    assert!(
        lines[2].starts_with("b.fa") && fields(lines[2])[1..8].join(" ") == "FASTA DNA 1 4 4 4.0 4"
    );
    assert!(
        lines[3].starts_with("c.fq") && fields(lines[3])[1..8].join(" ") == "FASTQ DNA 1 4 4 4.0 4"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn continues_after_a_missing_file() {
    let dir = tempdir("errors");

    fs::write(dir.join("ok.fa"), ">s\nACGT\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["stats", "-T", "missing.fa", "ok.fa"])
        .output()
        .unwrap();

    // The valid file is still reported, but the exit status is non-zero.
    assert!(!out.status.success());

    let stdout = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 2);
    assert!(lines[1].starts_with("ok.fa"));

    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("missing.fa"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn basename_applies_to_all_files() {
    let dir = tempdir("basename");

    fs::create_dir_all(dir.join("sub")).unwrap();
    fs::write(dir.join("sub/x.fa"), ">x\nACGT\n").unwrap();
    fs::write(dir.join("y.fa"), ">y\nACGT\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["stats", "-b", "-T", "sub/x.fa", "y.fa"])
        .output()
        .unwrap();

    assert!(out.status.success());

    let text = String::from_utf8(out.stdout).unwrap();
    let names: Vec<&str> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(names, ["x.fa", "y.fa"]);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn tabular_output_is_aligned() {
    let dir = tempdir("align");

    fs::write(dir.join("a.fa"), ">a\nACGT\n").unwrap();
    fs::write(dir.join("a-much-longer-file-name.fa"), ">b\nACGTACGTAC\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["stats", "-T", "a.fa", "a-much-longer-file-name.fa"])
        .output()
        .unwrap();

    assert!(out.status.success());

    let text = String::from_utf8(out.stdout).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 3);

    // Every field is padded to the column width, so the byte offsets of the
    // tab-separated columns are identical on all rows.
    let column_offsets =
        |line: &str| -> Vec<usize> { line.match_indices('\t').map(|(i, _)| i).collect() };

    let header_offsets = column_offsets(lines[0]);
    for line in &lines[1..] {
        assert_eq!(column_offsets(line), header_offsets);
    }
}

#[test]
fn a_subcommand_is_required() {
    let dir = tempdir("subcommand-required");
    fs::write(dir.join("a.fa"), ">a\nACGT\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .arg("a.fa")
        .output()
        .unwrap();

    assert!(!out.status.success());
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("subcommand") || stderr.contains("Usage"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn fa2fq_and_fq2fa_convert_records() {
    let dir = tempdir("convert");
    fs::write(dir.join("a.fa"), ">a desc\nACGT\nNN\n>b\nacgt\n").unwrap();
    fs::write(dir.join("a.fq"), "@r desc\nACGT\n+\nIIII\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["fa2fq", "a.fa"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "@a desc\nACGTNN\n+\nIIIIII\n@b\nacgt\n+\nIIII\n"
    );

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["fq2fa", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), ">r desc\nACGT\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn fa2fq_handles_an_empty_sequence_before_another_record() {
    let dir = tempdir("fa2fq-empty");
    fs::write(dir.join("a.fa"), ">empty\n>full\nACGT\n>last\nTT\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["fa2fq", "a.fa"])
        .output()
        .unwrap();

    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "@empty\n\n+\n\n@full\nACGT\n+\nIIII\n@last\nTT\n+\nII\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

/// Three wrapped FASTQ records: 100 bp sequence/quality split over two lines.
fn wrapped_fastq() -> String {
    let mut out = String::new();
    for i in 0..3 {
        let seq = "A".repeat(100);
        let qual = "I".repeat(100);
        out.push_str(&format!("@r{i} desc\n"));
        for line in seq.as_bytes().chunks(60) {
            out.push_str(std::str::from_utf8(line).unwrap());
            out.push('\n');
        }
        out.push_str("+\n");
        for line in qual.as_bytes().chunks(60) {
            out.push_str(std::str::from_utf8(line).unwrap());
            out.push('\n');
        }
    }
    out
}

#[test]
fn wrapped_fastq_is_supported_end_to_end() {
    let dir = tempdir("wrapped-fastq");
    let body = wrapped_fastq();
    fs::write(dir.join("a.fq"), &body).unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["stats", "-T", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());

    let text = String::from_utf8(out.stdout).unwrap();
    let fields: Vec<&str> = text
        .lines()
        .nth(1)
        .unwrap()
        .split('\t')
        .map(str::trim)
        .collect();
    assert_eq!(fields[1..5].join(" "), "FASTQ DNA 3 300");

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["fq2fa", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let expected_seq = "A".repeat(100);
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        format!(">r0 desc\n{expected_seq}\n>r1 desc\n{expected_seq}\n>r2 desc\n{expected_seq}\n")
    );

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["head", "-n", "2", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        &body[..body.find("@r2").unwrap()]
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn head_takes_the_first_n_records() {
    let dir = tempdir("head");
    fs::write(dir.join("a.fa"), ">a\nACGT\n>b\nACGTAC\n>c\nAA\n").unwrap();
    fs::write(
        dir.join("a.fq"),
        "@a\nACGT\n+\nIIII\n@b\nACGTAC\n+\nIIIIII\n@c\nAA\n+\nII\n",
    )
    .unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["head", "-n", "2", "a.fa"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        ">a\nACGT\n>b\nACGTAC\n"
    );

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["head", "-n", "2", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        "@a\nACGT\n+\nIIII\n@b\nACGTAC\n+\nIIIIII\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn head_applies_n_across_all_inputs() {
    let dir = tempdir("head-multiple");
    fs::write(dir.join("a.fa"), ">a1\nA\n>a2\nC\n").unwrap();
    fs::write(dir.join("b.fa"), ">b1\nG\n>b2\nT\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["head", "-n", "3", "a.fa", "b.fa"])
        .output()
        .unwrap();

    assert!(out.status.success());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        ">a1\nA\n>a2\nC\n>b1\nG\n"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn merge_concatenates_in_order_and_rejects_mixed_formats() {
    let dir = tempdir("merge");
    fs::write(dir.join("a.fa"), ">a\nACGT\n").unwrap();
    fs::write(dir.join("b.fa"), ">b\nTTTT\n").unwrap();
    fs::write(dir.join("c.fq"), "@c\nACGT\n+\nIIII\n").unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["merge", "a.fa", "b.fa"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert!(out.stderr.is_empty());
    assert_eq!(
        String::from_utf8(out.stdout).unwrap(),
        ">a\nACGT\n>b\nTTTT\n"
    );

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["merge", "a.fa", "b.fa", "-o", "merged.fa.gz"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let file = fs::File::open(dir.join("merged.fa.gz")).unwrap();
    let mut decoder = MultiGzDecoder::new(file);
    let mut merged = String::new();
    decoder.read_to_string(&mut merged).unwrap();
    assert_eq!(merged, ">a\nACGT\n>b\nTTTT\n");

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["merge", "a.fa", "c.fq"])
        .output()
        .unwrap();
    assert!(!out.status.success());
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("mixed FASTA and FASTQ"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn merge_groups_many_small_gzip_files_and_compresses_gzip_output() {
    let dir = tempdir("merge-grouped-gzip");
    let mut files = Vec::new();
    let mut expected = String::new();

    for i in 0..25 {
        let name = format!("part-{i:02}.fa.gz");
        let content = format!(">seq{i}\nACGTACGTACGT\n");
        expected.push_str(&content);

        let file = fs::File::create(dir.join(&name)).unwrap();
        let mut encoder = GzEncoder::new(file, Compression::fast());
        encoder.write_all(content.as_bytes()).unwrap();
        encoder.finish().unwrap();
        files.push(name);
    }

    let mut command = Command::new(bin());
    command
        .current_dir(&dir)
        .args(["merge", "-t", "2", "-o", "merged.fa.gz"]);
    command.args(&files);
    let out = command.output().unwrap();

    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let file = fs::File::open(dir.join("merged.fa.gz")).unwrap();
    let mut decoder = MultiGzDecoder::new(file);
    let mut actual = String::new();
    decoder.read_to_string(&mut actual).unwrap();
    assert_eq!(actual, expected);

    // Group temporary files must not leak into the output directory.
    let leftovers: Vec<_> = fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().file_name())
        .filter(|name| name.to_string_lossy().starts_with(".fast-merge-"))
        .collect();
    assert!(leftovers.is_empty(), "temporary entries: {leftovers:?}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn global_options_work_on_either_side_of_the_subcommand() {
    let dir = tempdir("global-options");
    fs::write(dir.join("a.fa"), ">a\nACGT\n>b\nTTTT\n").unwrap();

    for args in [
        vec!["-t", "2", "head", "-n", "1", "a.fa"],
        vec!["head", "-n", "1", "-t", "2", "a.fa"],
    ] {
        let out = Command::new(bin())
            .current_dir(&dir)
            .args(args)
            .output()
            .unwrap();
        assert!(out.status.success());
        assert_eq!(String::from_utf8(out.stdout).unwrap(), ">a\nACGT\n");
    }

    let _ = fs::remove_dir_all(&dir);
}

fn fasta_records(n: usize) -> String {
    let mut out = String::new();
    for i in 0..n {
        out.push_str(&format!(">r{i} desc\nACGTACGTAC\n"));
    }
    out
}

#[test]
fn sample_selects_the_target_count_and_is_thread_independent() {
    let dir = tempdir("sample-deterministic");
    fs::write(dir.join("a.fa"), fasta_records(1000)).unwrap();

    let run = |threads: &str, seed: &str| {
        Command::new(bin())
            .current_dir(&dir)
            .args(["sample", "-s", "0.1", "--seed", seed, "-t", threads, "a.fa"])
            .output()
            .unwrap()
    };

    let one = run("1", "42");
    let four = run("4", "42");
    assert!(one.status.success());
    assert!(four.status.success());

    let text = String::from_utf8(one.stdout).unwrap();
    assert_eq!(
        text.lines().filter(|line| line.starts_with('>')).count(),
        100
    );
    assert_eq!(four.stdout, text.as_bytes());

    let other = run("1", "43");
    assert!(other.status.success());
    assert_ne!(other.stdout, text.as_bytes());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn sample_count_is_global_across_inputs() {
    let dir = tempdir("sample-multiple");
    fs::write(dir.join("a.fa"), fasta_records(60)).unwrap();
    fs::write(dir.join("b.fa"), fasta_records(40)).unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["sample", "-s", "0.5", "--seed", "7", "a.fa", "b.fa"])
        .output()
        .unwrap();

    assert!(out.status.success());
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(
        text.lines().filter(|line| line.starts_with('>')).count(),
        50
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn sample_result_is_independent_of_block_size() {
    let dir = tempdir("sample-block-size");
    fs::write(dir.join("a.fa"), fasta_records(100_000)).unwrap();

    let run = |block_size: &str| {
        Command::new(bin())
            .current_dir(&dir)
            .args([
                "sample", "-s", "0.37", "--seed", "123", "-t", "4", "-B", block_size, "a.fa",
            ])
            .output()
            .unwrap()
    };

    let one_mib = run("1M");
    let two_mib = run("2M");
    assert!(one_mib.status.success());
    assert!(two_mib.status.success());
    assert_eq!(one_mib.stdout, two_mib.stdout);

    let text = String::from_utf8(one_mib.stdout).unwrap();
    assert_eq!(
        text.lines().filter(|line| line.starts_with('>')).count(),
        37_000
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn sample_preserves_wrapped_fastq_and_full_proportion() {
    let dir = tempdir("sample-fastq");
    let body = wrapped_fastq();
    fs::write(dir.join("a.fq"), &body).unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["sample", "-s", "1", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), body);

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["sample", "-s", "0", "a.fq"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert!(out.stdout.is_empty());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn sample_reads_stdin_with_a_single_pass() {
    let dir = tempdir("sample-stdin");
    let body = fasta_records(20);

    let mut child = Command::new(bin())
        .current_dir(&dir)
        .args(["sample", "-s", "1", "--seed", "5"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(body.as_bytes())
        .unwrap();
    let out = child.wait_with_output().unwrap();

    assert!(out.status.success());
    assert_eq!(String::from_utf8(out.stdout).unwrap(), body);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn sample_rejects_an_invalid_proportion() {
    let dir = tempdir("sample-invalid");
    fs::write(dir.join("a.fa"), fasta_records(1)).unwrap();

    for proportion in ["-0.1", "1.1", "NaN"] {
        let out = Command::new(bin())
            .current_dir(&dir)
            .args(["sample", "-s", proportion, "a.fa"])
            .output()
            .unwrap();
        assert!(!out.status.success());
        let stderr = String::from_utf8(out.stderr).unwrap();
        assert!(stderr.contains("--proportion"));
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn split_writes_fasta_parts_by_record_count() {
    let dir = tempdir("split-fasta");
    let body = fasta_records(5);
    fs::write(dir.join("a.fa"), &body).unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-n", "2", "a.fa"])
        .output()
        .unwrap();

    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.stdout.is_empty());

    let part1 = fs::read_to_string(dir.join("a.part_001.fa")).unwrap();
    let part2 = fs::read_to_string(dir.join("a.part_002.fa")).unwrap();
    let part3 = fs::read_to_string(dir.join("a.part_003.fa")).unwrap();
    assert_eq!(
        part1.lines().filter(|line| line.starts_with('>')).count(),
        2
    );
    assert_eq!(
        part2.lines().filter(|line| line.starts_with('>')).count(),
        2
    );
    assert_eq!(
        part3.lines().filter(|line| line.starts_with('>')).count(),
        1
    );
    assert_eq!(format!("{part1}{part2}{part3}"), body);
    assert!(!dir.join("a.part_004.fa").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn split_by_parts_distributes_records_without_splitting_records() {
    let dir = tempdir("split-parts");
    let body = fasta_records(100);
    fs::write(dir.join("a.fa"), &body).unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-p", "3", "a.fa"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let counts: Vec<usize> = (1..=3)
        .map(|part| {
            let text = fs::read_to_string(dir.join(format!("a.part_{part:03}.fa"))).unwrap();
            text.lines().filter(|line| line.starts_with('>')).count()
        })
        .collect();
    assert_eq!(counts, [33, 33, 34]);
    assert!(!dir.join("a.part_004.fa").exists());

    let one = fasta_records(1);
    fs::write(dir.join("one.fa"), &one).unwrap();
    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-p", "3", "one.fa"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        fs::read_to_string(dir.join("one.part_001.fa")).unwrap(),
        one
    );
    assert!(!dir.join("one.part_002.fa").exists());
    assert!(!dir.join("one.part_003.fa").exists());

    let two = fasta_records(2);
    fs::write(dir.join("two.fa"), &two).unwrap();
    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-p", "3", "two.fa"])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(
        fs::read_to_string(dir.join("two.part_001.fa")).unwrap()
            + &fs::read_to_string(dir.join("two.part_002.fa")).unwrap(),
        two
    );
    assert!(!dir.join("two.part_003.fa").exists());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn split_is_thread_independent_and_supports_output_options() {
    let dir = tempdir("split-threads");
    let body = fasta_records(1001);
    fs::write(dir.join("a.fa"), &body).unwrap();

    let one = Command::new(bin())
        .current_dir(&dir)
        .args([
            "split", "-n", "1,000", "-t", "1", "-O", "one", "-P", "part", "a.fa",
        ])
        .output()
        .unwrap();
    let four = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-n", "1k", "-t", "4", "-O", "four", "a.fa"])
        .output()
        .unwrap();

    assert!(one.status.success());
    assert!(four.status.success());
    let one_body = fs::read_to_string(dir.join("one/part.part_001.fa")).unwrap()
        + &fs::read_to_string(dir.join("one/part.part_002.fa")).unwrap();
    let four_body = fs::read_to_string(dir.join("four/a.part_001.fa")).unwrap()
        + &fs::read_to_string(dir.join("four/a.part_002.fa")).unwrap();
    assert_eq!(one_body, body);
    assert_eq!(four_body, body);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn split_preserves_gzip_and_wrapped_fastq_records() {
    let dir = tempdir("split-gzip-fastq");
    let body = wrapped_fastq();

    let file = fs::File::create(dir.join("a.fq.gz")).unwrap();
    let mut encoder = GzEncoder::new(file, Compression::fast());
    encoder.write_all(body.as_bytes()).unwrap();
    encoder.finish().unwrap();

    let out = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-n", "2", "a.fq.gz"])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let mut actual = String::new();
    for part in ["a.part_001.fq.gz", "a.part_002.fq.gz"] {
        let file = fs::File::open(dir.join(part)).unwrap();
        let mut decoder = MultiGzDecoder::new(file);
        decoder.read_to_string(&mut actual).unwrap();
    }
    assert_eq!(actual, body);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn split_reads_stdin_and_rejects_invalid_counts() {
    let dir = tempdir("split-stdin");
    let body = fasta_records(5);

    let mut child = Command::new(bin())
        .current_dir(&dir)
        .args(["split", "-n", "2", "-O", "out", "-P", "stdin"])
        .stdin(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(body.as_bytes())
        .unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());

    let part1 = fs::read_to_string(dir.join("out/stdin.part_001.fa")).unwrap();
    let part2 = fs::read_to_string(dir.join("out/stdin.part_002.fa")).unwrap();
    let part3 = fs::read_to_string(dir.join("out/stdin.part_003.fa")).unwrap();
    assert_eq!(format!("{part1}{part2}{part3}"), body);

    for count in ["0", "12X", "-1", "abc"] {
        let out = Command::new(bin())
            .current_dir(&dir)
            .args(["split", "-n", count])
            .output()
            .unwrap();
        assert!(!out.status.success(), "count {count:?} should fail");
    }

    for args in [
        vec!["split"],
        vec!["split", "-p", "0"],
        vec!["split", "--by-size", "2"],
    ] {
        let out = Command::new(bin())
            .current_dir(&dir)
            .args(args)
            .output()
            .unwrap();
        assert!(!out.status.success());
    }

    let _ = fs::remove_dir_all(&dir);
}
