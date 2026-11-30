//! Safe FASTQ input/output orchestration with upfront input opening, same-file protection,
//! transparent input decompression via `niffler`, parallel FASTQ parsing via `paraseq`,
//! and explicit output stream finalization.

use crate::cli::RunConfig;
use crate::compression::{IO_BUFFER_SIZE, OutputWriter};
use crate::primer::PrimerMatcher;
use crate::processor::{AmpliconProcessor, SharedOutput, Stats};
use anyhow::{Context, bail};
use paraseq::fastq;
use paraseq::prelude::*;
use std::fs::{self, File};
use std::io::{self, BufReader, Read, Write};
use std::path::Path;
use std::sync::{Arc, Mutex};

fn is_stdio(path: &Path) -> bool {
    path.as_os_str() == "-"
}

/// Refuse to overwrite the input file if `-i` and `-o` refer to the same underlying file.
fn ensure_distinct_files(input: &Path, output: &Path) -> anyhow::Result<()> {
    if is_stdio(input) || is_stdio(output) || !output.exists() {
        return Ok(());
    }

    if let (Ok(in_canon), Ok(out_canon)) = (fs::canonicalize(input), fs::canonicalize(output))
        && in_canon == out_canon
    {
        bail!(
            "Input and output resolve to the same file ({}); refusing to overwrite input",
            in_canon.display()
        );
    }

    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if let (Ok(in_meta), Ok(out_meta)) = (fs::metadata(input), fs::metadata(output))
            && in_meta.dev() == out_meta.dev()
            && in_meta.ino() == out_meta.ino()
        {
            bail!(
                "Input ({}) and output ({}) point to the same file; refusing to overwrite input",
                input.display(),
                output.display()
            );
        }
    }

    Ok(())
}

/// Open and transparently decompress the input stream (file or `-` stdin).
///
/// Regular empty files (0 bytes) bypass `niffler`'s 5-byte magic-header check and
/// yield an empty reader cleanly.
fn open_input_reader(input: &Path) -> anyhow::Result<Box<dyn Read + Send>> {
    if is_stdio(input) {
        let buffered = BufReader::with_capacity(IO_BUFFER_SIZE, io::stdin());
        let (decompressed, _format) = niffler::send::get_reader(Box::new(buffered))
            .context("Failed to initialize input stream from stdin")?;
        return Ok(decompressed);
    }

    let file = File::open(input)
        .with_context(|| format!("Failed to open input FASTQ '{}'", input.display()))?;
    if file.metadata().map(|m| m.len() == 0).unwrap_or(false) {
        return Ok(Box::new(io::empty()));
    }

    let buffered = BufReader::with_capacity(IO_BUFFER_SIZE, file);
    let (decompressed, _format) =
        niffler::send::get_reader(Box::new(buffered)).with_context(|| {
            format!(
                "Failed to detect compression format for input FASTQ '{}'",
                input.display()
            )
        })?;
    Ok(decompressed)
}

/// Create the output stream (file or `-` stdout), creating parent directories if needed.
fn open_output_writer(cfg: &RunConfig) -> anyhow::Result<OutputWriter> {
    let raw_writer: Box<dyn Write + Send> = if is_stdio(&cfg.output) {
        Box::new(io::stdout())
    } else {
        if let Some(parent) = cfg.output.parent()
            && !parent.as_os_str().is_empty()
        {
            fs::create_dir_all(parent).with_context(|| {
                format!("Failed to create output directory '{}'", parent.display())
            })?;
        }
        let file = File::create(&cfg.output)
            .with_context(|| format!("Failed to create output FASTQ '{}'", cfg.output.display()))?;
        Box::new(file)
    };

    OutputWriter::new(raw_writer, cfg.compression, cfg.threads).with_context(|| {
        format!(
            "Failed to initialize {} encoder for '{}'",
            cfg.compression,
            cfg.output.display()
        )
    })
}

/// Process a FASTQ stream with parallel Sassy primer trimming, filtering, and compression.
pub fn process_fastq(cfg: &RunConfig) -> anyhow::Result<Stats> {
    // 1. Open and validate input BEFORE touching any output path or directory.
    let decompressed = open_input_reader(&cfg.input)?;

    // 2. Refuse to truncate input if `-i` and `-o` point to the same file.
    ensure_distinct_files(&cfg.input, &cfg.output)?;

    // 3. Open output encoder only after input is ready.
    let output_writer = open_output_writer(cfg)?;
    let shared = Arc::new(Mutex::new(SharedOutput::new(output_writer)));

    // 4. Run parallel FASTQ parsing & trimming.
    let matcher = PrimerMatcher::new(cfg.primers.clone(), cfg.search);
    let mut processor = AmpliconProcessor::new(matcher, cfg.filter, Arc::clone(&shared));

    let mut reader = fastq::Reader::new(decompressed);
    let source_name = if is_stdio(&cfg.input) {
        "<stdin>".to_string()
    } else {
        cfg.input.display().to_string()
    };
    reader.set_source_name(source_name);

    let process_res = reader
        .process_parallel(&mut processor, cfg.threads)
        .with_context(|| format!("Error while processing FASTQ '{}'", cfg.input.display()));

    // Drop processor so `shared` has a unique owner before finalizing the encoder.
    drop(processor);

    let shared_state = Arc::try_unwrap(shared)
        .map_err(|_| {
            anyhow::anyhow!("Internal error: output writer still shared after processing")
        })?
        .into_inner()
        .map_err(|_| anyhow::anyhow!("Output writer lock was poisoned"))?;

    // Always call `finish()` explicitly (prevents `ParCompress::drop` from panicking on error).
    let finish_res = shared_state.writer.finish().with_context(|| {
        format!(
            "Failed to finalize compressed output '{}'",
            cfg.output.display()
        )
    });

    process_res?;
    finish_res?;

    Ok(shared_state.stats)
}
