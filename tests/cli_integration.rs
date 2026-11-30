use std::collections::BTreeMap;
use std::fs;
use std::io::{Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};
use tempfile::tempdir;

const BIN: &str = env!("CARGO_BIN_EXE_primerpincer");
const TOY_FASTQ: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/example_data/raw/ATCC-MSA1003-toy-example.fastq.gz"
);
const FWD_27F: &str = "AGRGTTYGATYMTGGCTCAG";
const REV_1492R: &str = "RGYTACCTTGTTACGACTT";

fn decompress_file(path: &Path) -> String {
    let file = fs::File::open(path).expect("open output file");
    let (mut reader, _fmt) = niffler::get_reader(Box::new(file)).expect("niffler decompress");
    let mut out = String::new();
    reader.read_to_string(&mut out).expect("read decompressed");
    out
}

fn parse_fastq_map(content: &str) -> BTreeMap<String, (String, String)> {
    let lines: Vec<&str> = content.lines().collect();
    assert_eq!(
        lines.len() % 4,
        0,
        "FASTQ line count must be divisible by 4"
    );
    let mut map = BTreeMap::new();
    for chunk in lines.chunks_exact(4) {
        assert!(chunk[0].starts_with('@'), "missing @ header: {}", chunk[0]);
        assert_eq!(chunk[2], "+", "invalid separator: {}", chunk[2]);
        assert_eq!(
            chunk[1].len(),
            chunk[3].len(),
            "seq/qual len mismatch on {}",
            chunk[0]
        );
        map.insert(
            chunk[0].to_string(),
            (chunk[1].to_string(), chunk[3].to_string()),
        );
    }
    map
}

#[test]
fn end_to_end_auto_compression_all_codecs_and_thread_consistency() {
    let dir = tempdir().unwrap();

    // Baseline single-threaded plain FASTQ (inferred from .fastq via default -c auto)
    let plain_t1 = dir.path().join("t1.fastq");
    let status = Command::new(BIN)
        .args([
            "-i",
            TOY_FASTQ,
            "-o",
            plain_t1.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
            "-w",
            "200",
            "-m",
            "1300",
            "-M",
            "1600",
            "-q",
            "20",
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        status.status.success(),
        "t1 run failed: {}",
        String::from_utf8_lossy(&status.stderr)
    );
    let plain_content = fs::read_to_string(&plain_t1).unwrap();
    let baseline = parse_fastq_map(&plain_content);
    assert!(
        !baseline.is_empty(),
        "expected trimmed reads from toy dataset"
    );
    for (id, (seq, _qual)) in &baseline {
        assert!(
            (1300..=1600).contains(&seq.len()),
            "read {id} length {} outside [1300, 1600]",
            seq.len()
        );
    }

    // Verify t=4 parallel gzip (`auto` from `.fastq.gz`) matches t=1 plain on the full toy dataset
    let gz_t4 = dir.path().join("t4.fastq.gz");
    let out = Command::new(BIN)
        .args([
            "-i",
            TOY_FASTQ,
            "-o",
            gz_t4.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
            "-w",
            "200",
            "-m",
            "1300",
            "-M",
            "1600",
            "-q",
            "20",
            "-t",
            "4",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "t4 gzip run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        parse_fastq_map(&decompress_file(&gz_t4)),
        baseline,
        "mismatch between t=1 plain and t=4 gzip on toy dataset"
    );

    // Verify all 5 output codecs under `-c auto` and explicit `-c gz` (t=1) on a synthetic dataset
    let synth_in = dir.path().join("synth.fastq");
    let mut synth_data = String::new();
    let fwd_concrete = "AGAGTTTGATCATGGCTCAG";
    let rev_rc_concrete = "AAGTCGTAACAAGGTAACC";
    let amp = "ACGT".repeat(50);
    let qual = "I".repeat(fwd_concrete.len() + amp.len() + rev_rc_concrete.len());
    for idx in 0..40 {
        synth_data.push_str(&format!(
            "@read_{idx}\n{fwd_concrete}{amp}{rev_rc_concrete}\n+\n{qual}\n"
        ));
    }
    fs::write(&synth_in, &synth_data).unwrap();

    let synth_plain = dir.path().join("synth.fastq.out");
    let out = Command::new(BIN)
        .args([
            "-i",
            synth_in.to_str().unwrap(),
            "-o",
            synth_plain.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    let synth_baseline = parse_fastq_map(&fs::read_to_string(&synth_plain).unwrap());
    assert_eq!(synth_baseline.len(), 40);

    for ext in ["fastq.gz", "fastq.zst", "fastq.bz2", "fastq.xz"] {
        let out_path = dir.path().join(format!("synth_t4.{ext}"));
        let out = Command::new(BIN)
            .args([
                "-i",
                synth_in.to_str().unwrap(),
                "-o",
                out_path.to_str().unwrap(),
                "-f",
                FWD_27F,
                "-r",
                REV_1492R,
                "-t",
                "4",
            ])
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "run failed for {ext}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(
            parse_fastq_map(&decompress_file(&out_path)),
            synth_baseline,
            "codec round-trip mismatch for {ext}"
        );
    }

    // Explicit `gz` alias with single-threaded flate2/zlib-rs path
    let gz_t1 = dir.path().join("synth_t1.out");
    let out = Command::new(BIN)
        .args([
            "-i",
            synth_in.to_str().unwrap(),
            "-o",
            gz_t1.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
            "-t",
            "1",
            "-c",
            "gz",
        ])
        .output()
        .unwrap();
    assert!(out.status.success());
    assert_eq!(parse_fastq_map(&decompress_file(&gz_t1)), synth_baseline);
}

#[test]
fn stdin_stdout_piping_and_quiet_flag() {
    let input_bytes = fs::read(TOY_FASTQ).unwrap();
    let mut child = Command::new(BIN)
        .args([
            "-i", "-", "-o", "-", "-f", FWD_27F, "-r", REV_1492R, "-w", "200", "-m", "1300", "-M",
            "1600", "-q", "20", "-t", "2", "--quiet",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    let mut stdin = child.stdin.take().unwrap();
    let feeder = std::thread::spawn(move || {
        stdin.write_all(&input_bytes).unwrap();
    });
    let out = child.wait_with_output().unwrap();
    feeder.join().unwrap();
    assert!(
        out.status.success(),
        "stdin/stdout run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(
        out.stderr.is_empty(),
        "expected empty stderr under --quiet, got: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let stdout_str = String::from_utf8(out.stdout).unwrap();
    let records = parse_fastq_map(&stdout_str);
    assert!(!records.is_empty());
}

#[test]
fn refuses_same_input_and_output_without_truncating_input() {
    let dir = tempdir().unwrap();
    let file_path = dir.path().join("reads.fastq");
    let original = "@read1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n";
    fs::write(&file_path, original).unwrap();

    let out = Command::new(BIN)
        .args([
            "-i",
            file_path.to_str().unwrap(),
            "-o",
            file_path.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();

    assert!(!out.status.success(), "must reject identical -i and -o");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("same file"),
        "expected clear same-file error, got: {stderr}"
    );
    assert_eq!(
        fs::read_to_string(&file_path).unwrap(),
        original,
        "input file must NOT be truncated"
    );
}

#[test]
fn missing_input_fails_with_context_and_creates_no_output_or_dirs() {
    let dir = tempdir().unwrap();
    let missing = dir.path().join("does_not_exist.fastq.gz");
    let nested_out_dir = dir.path().join("should_not_be_created");
    let nested_out = nested_out_dir.join("out.fastq.gz");

    let out = Command::new(BIN)
        .args([
            "-i",
            missing.to_str().unwrap(),
            "-o",
            nested_out.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
        ])
        .output()
        .unwrap();

    assert!(!out.status.success());
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(
        stderr.contains("does_not_exist.fastq.gz"),
        "error should name missing input path, got: {stderr}"
    );
    assert!(
        !nested_out_dir.exists(),
        "output directory must not be created when input open fails"
    );
}

#[test]
fn rejects_fasta_input_and_handles_empty_fastq() {
    let dir = tempdir().unwrap();

    // FASTA input should fail cleanly
    let fasta = dir.path().join("bad.fasta");
    fs::write(&fasta, ">seq1\nACGTACGTACGTACGT\n").unwrap();
    let out_fasta = dir.path().join("out_fasta.fastq");
    let res = Command::new(BIN)
        .args([
            "-i",
            fasta.to_str().unwrap(),
            "-o",
            out_fasta.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();
    assert!(!res.status.success(), "FASTA input must be rejected");

    // Empty 0-byte FASTQ produces valid empty output
    let empty = dir.path().join("empty.fastq");
    fs::write(&empty, b"").unwrap();
    let out_empty = dir.path().join("out_empty.fastq.gz");
    let res = Command::new(BIN)
        .args([
            "-i",
            empty.to_str().unwrap(),
            "-o",
            out_empty.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "empty input failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    // Valid empty gzip file decompresses to empty string
    let mut decoder = flate2::read::GzDecoder::new(fs::File::open(&out_empty).unwrap());
    let mut decoded = String::new();
    decoder.read_to_string(&mut decoded).unwrap();
    assert!(decoded.is_empty());
}

#[test]
fn rejects_invalid_cli_arguments_and_removed_algorithm_flag() {
    let dir = tempdir().unwrap();
    let dummy_in = dir.path().join("in.fastq");
    fs::write(&dummy_in, b"").unwrap();
    let dummy_out = dir.path().join("out.fastq");
    let i = dummy_in.to_str().unwrap();
    let o = dummy_out.to_str().unwrap();

    let invalid_cases: &[&[&str]] = &[
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-e", "1.0"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-e", "15"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-e", "-0.1"],
        &["-i", i, "-o", o, "-f", "", "-r", "ACGT"],
        &["-i", i, "-o", o, "-f", "ACGX", "-r", "ACGT"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-w", "0"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-O", "0"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-t", "0"],
        &[
            "-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-m", "2000", "-M", "1000",
        ],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-q", "NaN"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-q", "95"],
        &["-i", i, "-o", o, "-f", "ACGT", "-r", "ACGT", "-a", "sassy"],
    ];

    for args in invalid_cases {
        let out = Command::new(BIN).args(*args).output().unwrap();
        assert!(
            !out.status.success(),
            "expected failure for invalid args {args:?}"
        );
    }
}

#[test]
fn reverses_quality_scores_when_reverse_complementing_scenario2_reads() {
    let dir = tempdir().unwrap();
    let input = dir.path().join("orient.fastq");
    let output = dir.path().join("trimmed.fastq");

    let fwd = "ACGTACGTTAGCTAGCATGC"; // 20 bp
    let rev = "GCTAGCTAGGATCCGAATTC"; // 20 bp
    // Reverse complement of fwd = GCATGCTAGCTAACGTACGT
    let fwd_rc = "GCATGCTAGCTAACGTACGT";
    // Amplicon on reverse strand = "AAATTTGGGCCC" -> RC = "GGGCCCAAATTT"
    // Distinct quality profile "ABCDEFGHIJKL" -> reversed = "LKJIHGFEDCBA"
    let read_seq = format!("{rev}AAATTTGGGCCC{fwd_rc}");
    let read_qual = format!(
        "{}ABCDEFGHIJKL{}",
        "I".repeat(rev.len()),
        "I".repeat(fwd_rc.len())
    );
    fs::write(&input, format!("@rc_read\n{read_seq}\n+\n{read_qual}\n")).unwrap();

    let out = Command::new(BIN)
        .args([
            "-i",
            input.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "-f",
            fwd,
            "-r",
            rev,
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );

    let records = parse_fastq_map(&fs::read_to_string(&output).unwrap());
    let (seq, qual) = records.get("@rc_read").expect("expected trimmed rc_read");
    assert_eq!(seq, "GGGCCCAAATTT");
    assert_eq!(qual, "LKJIHGFEDCBA");
}
