use primerpincer::{
    FilterConfig, PrimerMatcher, PrimerSet, SearchConfig, mean_phred_score, reverse_complement,
};

#[test]
fn core_library_api_trims_and_filters_without_io_or_cli() {
    let primers = PrimerSet::new("AGRGTTYGATYMTGGCTCAG", "RGYTACCTTGTTACGACTT").unwrap();
    let search = SearchConfig::default();
    assert!(search.validate().is_ok());

    let mut matcher = PrimerMatcher::new(primers, search);
    let fwd = b"AGAGTTTGATCATGGCTCAG";
    let rev_rc = b"AAGTCGTAACAAGGTAACC";
    let amplicon = b"CGTACGTAGCTAGCTAGCTAGCTACGATCG";

    let mut read = Vec::new();
    read.extend_from_slice(fwd);
    read.extend_from_slice(amplicon);
    read.extend_from_slice(rev_rc);

    let region = matcher.search_primers(&read).expect("forward match");
    assert!(!region.reverse_complement);
    assert_eq!(&read[region.start..region.end], amplicon);

    let rc_read = reverse_complement(&read);
    let rc_region = matcher.search_primers(&rc_read).expect("reverse match");
    assert!(rc_region.reverse_complement);
    assert_eq!(
        reverse_complement(&rc_read[rc_region.start..rc_region.end]),
        amplicon
    );

    let filter = FilterConfig::new(Some(20), Some(40), Some(20.0));
    assert!(filter.validate().is_ok());
    assert_eq!(filter.min_average_quality(), Some(20.0));
    assert!(filter.passes_size(amplicon.len()));
    assert!(filter.passes_quality(&vec![b'5'; amplicon.len()]));
    assert!((mean_phred_score(&[b'5'; 10]) - 20.0).abs() < 1e-9);

    let bad_search = SearchConfig {
        max_n_frac: 1.5,
        ..SearchConfig::default()
    };
    assert!(bad_search.validate().is_err());
}

#[cfg(feature = "io")]
mod io_api_tests {
    use primerpincer::{
        FilterConfig, OutputCompression, PipelineConfig, PrimerSet, SearchConfig, process_fastx,
        process_reader_writer,
    };
    use std::fs;
    use std::io::Cursor;
    use tempfile::tempdir;

    const FWD: &str = "ACGTACGTTAGCTAGCATGC";
    const REV: &str = "GCTAGCTAGGATCCGAATTC";
    const FWD_RC: &str = "GCATGCTAGCTAACGTACGT";
    const REV_RC: &str = "GAATTCGGATCCTAGCTAGC";

    #[test]
    fn process_reader_writer_handles_multiline_fasta_fastq_empty_and_rejects_fasta_qual() {
        let primers = PrimerSet::new(FWD, REV).unwrap();

        // Multi-line FASTA with Scenario 1 + Scenario 2 reads
        let fasta = format!(
            ">r1 desc\n{FWD}\nAAAACCCCGGGGTTTT\n{REV_RC}\n\
             >r2\n{REV}AAATTTGGGCCC{FWD_RC}\n"
        );
        let (stats, out) = process_reader_writer(
            Cursor::new(fasta.as_bytes()),
            Vec::new(),
            &primers,
            SearchConfig::default(),
            FilterConfig::default(),
            1,
        )
        .unwrap();
        assert_eq!(stats.input, 2);
        assert_eq!(stats.trimmed, 2);
        assert_eq!(stats.rc_oriented, 1);
        assert_eq!(stats.written, 2);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            ">r1 desc\nAAAACCCCGGGGTTTT\n>r2\nGGGCCCAAATTT\n"
        );

        // FASTA with quality filter must fail fast
        for q in [20.0, 0.0] {
            let err = process_reader_writer(
                Cursor::new(fasta.as_bytes()),
                Vec::new(),
                &primers,
                SearchConfig::default(),
                FilterConfig::new(None, None, Some(q)),
                1,
            )
            .unwrap_err();
            assert!(
                err.to_string().contains("FASTA"),
                "expected FASTA error for q={q}, got: {err}"
            );
        }

        // FASTQ with quality filter
        let good_seq = format!("{FWD}AAAACCCCGGGGTTTT{REV_RC}");
        let good_qual = "I".repeat(good_seq.len());
        let bad_qual = "!".repeat(good_seq.len());
        let fastq = format!("@good\n{good_seq}\n+\n{good_qual}\n@bad\n{good_seq}\n+\n{bad_qual}\n");
        let (stats, out) = process_reader_writer(
            Cursor::new(fastq.as_bytes()),
            Vec::new(),
            &primers,
            SearchConfig::default(),
            FilterConfig::new(None, None, Some(20.0)),
            1,
        )
        .unwrap();
        assert_eq!(stats.input, 2);
        assert_eq!(stats.quality_filtered, 1);
        assert_eq!(stats.written, 1);
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "@good\nAAAACCCCGGGGTTTT\n+\nIIIIIIIIIIIIIIII\n"
        );

        // Empty stream returns zeroed stats cleanly
        let (stats, out) = process_reader_writer(
            Cursor::new(b"".as_slice()),
            Vec::new(),
            &primers,
            SearchConfig::default(),
            FilterConfig::default(),
            1,
        )
        .unwrap();
        assert_eq!(stats.input, 0);
        assert!(out.is_empty());
    }

    #[test]
    fn process_fastx_trims_file_via_pipeline_config() {
        let dir = tempdir().unwrap();
        let input = dir.path().join("in.fasta");
        let output = dir.path().join("out.fasta");
        fs::write(&input, format!(">seq1\n{FWD}ACGTACGTACGT{REV_RC}\n")).unwrap();

        let cfg = PipelineConfig {
            input,
            output: output.clone(),
            primers: PrimerSet::new(FWD, REV).unwrap(),
            search: SearchConfig::default(),
            filter: FilterConfig::default(),
            threads: 2,
            compression: OutputCompression::Auto.resolve(&output),
        };
        let stats = process_fastx(&cfg).unwrap();
        assert_eq!(stats.written, 1);
        assert_eq!(
            fs::read_to_string(&output).unwrap(),
            ">seq1\nACGTACGTACGT\n"
        );
    }
}
