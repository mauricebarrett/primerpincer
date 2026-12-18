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
    let (chunks, remainder) = lines.as_chunks::<4>();
    assert!(
        remainder.is_empty(),
        "FASTQ line count must be divisible by 4"
    );
    let mut map = BTreeMap::new();
    for [header, seq, sep, qual] in chunks {
        assert!(header.starts_with('@'), "missing @ header: {header}");
        assert_eq!(*sep, "+", "invalid separator: {sep}");
        assert_eq!(seq.len(), qual.len(), "seq/qual len mismatch on {header}");
        map.insert(
            (*header).to_string(),
            ((*seq).to_string(), (*qual).to_string()),
        );
    }
    map
}

fn parse_fasta_map(content: &str) -> BTreeMap<String, String> {
    let lines: Vec<&str> = content.lines().collect();
    let (chunks, remainder) = lines.as_chunks::<2>();
    assert!(
        remainder.is_empty(),
        "single-line FASTA line count must be divisible by 2"
    );
    let mut map = BTreeMap::new();
    for [header, seq] in chunks {
        assert!(header.starts_with('>'), "missing > header: {header}");
        assert!(!seq.is_empty(), "empty sequence on {header}");
        map.insert((*header).to_string(), (*seq).to_string());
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
fn rejects_invalid_and_corrupt_inputs_and_handles_empty_streams() {
    let dir = tempdir().unwrap();

    // Non-FASTX plain text must fail cleanly without creating output directories
    let bad_text = dir.path().join("bad.txt");
    fs::write(&bad_text, "not a fasta or fastq file\n").unwrap();
    let bad_out_dir = dir.path().join("bad_out_dir");
    let bad_out = bad_out_dir.join("out.fastq");
    let res = Command::new(BIN)
        .args([
            "-i",
            bad_text.to_str().unwrap(),
            "-o",
            bad_out.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();
    assert!(!res.status.success(), "non-FASTX input must be rejected");
    assert!(
        !bad_out_dir.exists(),
        "output directory must not be created for invalid non-FASTX input"
    );

    // Truncated / corrupt gzip must fail instead of being treated as empty
    let corrupt_gz = dir.path().join("corrupt.fastq.gz");
    fs::write(&corrupt_gz, [0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00]).unwrap();
    let corrupt_out_dir = dir.path().join("corrupt_out_dir");
    let corrupt_out = corrupt_out_dir.join("out.fastq");
    let res = Command::new(BIN)
        .args([
            "-i",
            corrupt_gz.to_str().unwrap(),
            "-o",
            corrupt_out.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();
    assert!(!res.status.success(), "corrupt gzip must be rejected");
    assert!(
        !corrupt_out_dir.exists(),
        "output directory must not be created for corrupt gzip input"
    );

    // Empty 0-byte file produces valid empty gzip output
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
    let mut decoder = flate2::read::GzDecoder::new(fs::File::open(&out_empty).unwrap());
    let mut decoded = String::new();
    decoder.read_to_string(&mut decoded).unwrap();
    assert!(decoded.is_empty());

    // Valid empty .gz file (decompresses to 0 bytes) also succeeds
    let empty_gz = dir.path().join("empty.fasta.gz");
    {
        let enc = flate2::write::GzEncoder::new(
            fs::File::create(&empty_gz).unwrap(),
            flate2::Compression::fast(),
        );
        enc.finish().unwrap();
    }
    let out_empty_gz = dir.path().join("out_empty.fasta");
    let res = Command::new(BIN)
        .args([
            "-i",
            empty_gz.to_str().unwrap(),
            "-o",
            out_empty_gz.to_str().unwrap(),
            "-f",
            "ACGT",
            "-r",
            "ACGT",
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "empty gz input failed: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    assert!(fs::read_to_string(&out_empty_gz).unwrap().is_empty());

    // Empty stdin produces empty stdout cleanly
    let mut child = Command::new(BIN)
        .args(["-i", "-", "-o", "-", "-f", "ACGT", "-r", "ACGT", "--quiet"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    drop(child.stdin.take());
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "empty stdin failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.stdout.is_empty());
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

#[test]
fn fasta_multiline_crlf_orientation_size_filter_codecs_and_piping() {
    let dir = tempdir().unwrap();
    let fwd = "AGAGTTTGATCATGGCTCAG"; // concrete 27F
    let rev = "GGTTACCTTGTTACGACTT"; // concrete 1492R
    let fwd_rc = "CTGAGCCATGATCAAACTCT";
    let rev_rc = "AAGTCGTAACAAGGTAACC";

    let amp_fwd = "AAACCCGGGTTT".repeat(5); // 60 bp
    let amp_rev_strand = "TTTAAAGGGCCC".repeat(5); // 60 bp -> RC = GGGCCCTTTAAA * 5
    let expected_rc = "GGGCCCTTTAAA".repeat(5);
    let short_amp = "ACGTACGT"; // 8 bp (filtered by -m 20)

    // Mix single-line LF, multi-line CRLF wrapped reverse-strand, too-short, and unmatched records.
    let wrapped_rev_seq = format!("{rev}{amp_rev_strand}{fwd_rc}");
    let wrapped_rev_lines: String = wrapped_rev_seq
        .as_bytes()
        .chunks(20)
        .map(|chunk| format!("{}\r\n", std::str::from_utf8(chunk).unwrap()))
        .collect();

    let fasta_input = format!(
        ">fwd_1 sample=A\nTTTT{fwd}{amp_fwd}{rev_rc}AAAA\n\
         >rev_2 sample=B\r\n{wrapped_rev_lines}\
         >short_3\n{fwd}{short_amp}{rev_rc}\n\
         >no_primers\nCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC\n"
    );

    let in_path = dir.path().join("reads.fasta");
    fs::write(&in_path, &fasta_input).unwrap();

    // Baseline single-threaded plain FASTA
    let out_plain = dir.path().join("trimmed_t1.fa");
    let out = Command::new(BIN)
        .args([
            "-i",
            in_path.to_str().unwrap(),
            "-o",
            out_plain.to_str().unwrap(),
            "-f",
            FWD_27F,
            "-r",
            REV_1492R,
            "-m",
            "20",
            "-M",
            "100",
            "-t",
            "1",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "FASTA t1 run failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let baseline = parse_fasta_map(&fs::read_to_string(&out_plain).unwrap());
    assert_eq!(baseline.len(), 2);
    assert_eq!(baseline.get(">fwd_1 sample=A").unwrap(), &amp_fwd);
    assert_eq!(baseline.get(">rev_2 sample=B").unwrap(), &expected_rc);

    // Multi-threaded auto-compression across all compressed FASTA extensions
    for ext in ["fasta.gz", "fa.zst", "fna.bz2", "fasta.xz"] {
        let out_path = dir.path().join(format!("trimmed_t4.{ext}"));
        let res = Command::new(BIN)
            .args([
                "-i",
                in_path.to_str().unwrap(),
                "-o",
                out_path.to_str().unwrap(),
                "-f",
                FWD_27F,
                "-r",
                REV_1492R,
                "-m",
                "20",
                "-M",
                "100",
                "-t",
                "4",
            ])
            .output()
            .unwrap();
        assert!(
            res.status.success(),
            "FASTA run failed for {ext}: {}",
            String::from_utf8_lossy(&res.stderr)
        );
        assert_eq!(
            parse_fasta_map(&decompress_file(&out_path)),
            baseline,
            "FASTA codec round-trip mismatch for {ext}"
        );
    }

    // Compressed FASTA piped through stdin -> plain FASTA on stdout with --quiet
    let gz_bytes = fs::read(dir.path().join("trimmed_t4.fasta.gz")).unwrap();
    // Re-compress original input to test compressed FASTA stdin
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    encoder.write_all(fasta_input.as_bytes()).unwrap();
    let compressed_in = encoder.finish().unwrap();
    assert!(!gz_bytes.is_empty());

    let mut child = Command::new(BIN)
        .args([
            "-i", "-", "-o", "-", "-f", FWD_27F, "-r", REV_1492R, "-m", "20", "-M", "100", "-t",
            "2", "--quiet",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut stdin = child.stdin.take().unwrap();
    let feeder = std::thread::spawn(move || {
        stdin.write_all(&compressed_in).unwrap();
    });
    let pipe_out = child.wait_with_output().unwrap();
    feeder.join().unwrap();
    assert!(
        pipe_out.status.success(),
        "FASTA stdin/stdout failed: {}",
        String::from_utf8_lossy(&pipe_out.stderr)
    );
    assert!(pipe_out.stderr.is_empty());
    assert_eq!(
        parse_fasta_map(&String::from_utf8(pipe_out.stdout).unwrap()),
        baseline
    );
}

#[test]
fn fasta_rejects_quality_filter_before_creating_output() {
    let dir = tempdir().unwrap();
    let fasta = dir.path().join("reads.fasta");
    fs::write(
        &fasta,
        ">seq1\nAGAGTTTGATCATGGCTCAGACGTAAGTCGTAACAAGGTAACC\n",
    )
    .unwrap();

    for q in ["20", "0"] {
        let out_dir = dir.path().join(format!("should_not_exist_q{q}"));
        let out_file = out_dir.join("out.fasta");
        let res = Command::new(BIN)
            .args([
                "-i",
                fasta.to_str().unwrap(),
                "-o",
                out_file.to_str().unwrap(),
                "-f",
                FWD_27F,
                "-r",
                REV_1492R,
                "-q",
                q,
            ])
            .output()
            .unwrap();
        assert!(!res.status.success(), "FASTA with -q {q} must fail");
        let stderr = String::from_utf8_lossy(&res.stderr);
        assert!(
            stderr.contains("FASTA") && stderr.contains("--min-average-quality"),
            "expected clear FASTA quality error for -q {q}, got: {stderr}"
        );
        assert!(
            !out_dir.exists(),
            "output directory must not be created when FASTA + -q {q} fails"
        );
    }
}
