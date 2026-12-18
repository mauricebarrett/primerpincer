//! Safe FASTA/FASTQ input/output orchestration with upfront input validation,
//! same-file protection, transparent input decompression via `niffler`, parallel
//! FASTA/FASTQ parsing via `paraseq::fastx`, and explicit output stream finalization.

use crate::compression::{IO_BUFFER_SIZE, OutputWriter, ResolvedCompression};
use crate::filter::FilterConfig;
use crate::primer::{PrimerMatcher, PrimerSet, SearchConfig};
use crate::processor::{AmpliconProcessor, SharedOutput, Stats};
use anyhow::{Context, bail};
use paraseq::fastx;
use paraseq::prelude::*;
use std::fs::{self, File};
use std::io::{self, BufReader, Cursor, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// Validated pipeline configuration for [`process_fastx`].
#[derive(Debug, Clone)]
pub struct PipelineConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub primers: PrimerSet,
    pub search: SearchConfig,
    pub filter: FilterConfig,
    pub threads: usize,
    pub compression: ResolvedCompression,
}

impl PipelineConfig {
    /// Validate search, filter, and thread-count settings before starting I/O.
    pub fn validate(&self) -> anyhow::Result<()> {
        self.search.validate()?;
        self.filter.validate()?;
        if self.threads == 0 {
            bail!("--threads must be at least 1");
        }
        Ok(())
    }
}

fn is_stdio(path: &Path) -> bool {
    path.as_os_str() == "-"
}

/// Refuse to overwrite the input file if input and output refer to the same underlying file.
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

/// Read up to `buf.len()` bytes until either `buf` is full or clean EOF is reached.
fn read_up_to<R: Read>(reader: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

/// Open and transparently decompress the input stream (file or `-` stdin).
///
/// Streams with 0 bytes return `io::empty()`, and streams shorter than `niffler`'s 5-byte
/// magic-header threshold pass through uncompressed so tiny FASTA inputs work cleanly.
fn open_input_reader(input: &Path) -> anyhow::Result<Box<dyn Read + Send>> {
    let mut buffered: Box<dyn Read + Send> = if is_stdio(input) {
        Box::new(BufReader::with_capacity(IO_BUFFER_SIZE, io::stdin()))
    } else {
        let file = File::open(input)
            .with_context(|| format!("Failed to open input '{}'", input.display()))?;
        Box::new(BufReader::with_capacity(IO_BUFFER_SIZE, file))
    };

    let mut head = [0u8; 5];
    let n = read_up_to(&mut buffered, &mut head).with_context(|| {
        if is_stdio(input) {
            "Failed to read input stream from stdin".to_string()
        } else {
            format!("Failed to read input '{}'", input.display())
        }
    })?;

    if n == 0 {
        return Ok(Box::new(io::empty()));
    }
    if n < head.len() {
        return Ok(Box::new(Cursor::new(head[..n].to_vec())));
    }

    let chained = Box::new(Cursor::new(head).chain(buffered));
    let (decompressed, _format) = niffler::send::get_reader(chained).with_context(|| {
        if is_stdio(input) {
            "Failed to initialize input stream from stdin".to_string()
        } else {
            format!(
                "Failed to detect compression format for input '{}'",
                input.display()
            )
        }
    })?;
    Ok(decompressed)
}

type PeekedReader<R> = io::Chain<Cursor<[u8; 1]>, R>;

/// Peek the first decompressed byte to distinguish clean empty streams (`Ok(None)`) from
/// real I/O / decompression errors (e.g., truncated gzip), then initialize `paraseq::fastx::Reader`.
fn open_fastx_reader<R: Read>(
    mut reader: R,
    source_name: &str,
) -> anyhow::Result<Option<fastx::Reader<PeekedReader<R>>>> {
    let mut first = [0u8; 1];
    let n = read_up_to(&mut reader, &mut first)
        .with_context(|| format!("Failed to read input '{source_name}'"))?;
    if n == 0 {
        return Ok(None);
    }

    let mut fastx_reader = fastx::Reader::new(Cursor::new(first).chain(reader))
        .with_context(|| format!("Failed to parse FASTA/FASTQ input '{source_name}'"))?;
    fastx_reader.set_source_name(source_name);
    Ok(Some(fastx_reader))
}

fn validate_format_filters(
    format: fastx::Format,
    filter: &FilterConfig,
    source_name: &str,
) -> anyhow::Result<()> {
    if format == fastx::Format::Fasta && filter.min_average_quality().is_some() {
        bail!(
            "--min-average-quality cannot be used with FASTA input '{source_name}' (FASTA records have no quality scores)"
        );
    }
    Ok(())
}

/// Create the output stream (file or `-` stdout), creating parent directories if needed.
fn open_output_writer(cfg: &PipelineConfig) -> anyhow::Result<OutputWriter> {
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
            .with_context(|| format!("Failed to create output '{}'", cfg.output.display()))?;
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

fn run_fastx_reader<R, W>(
    reader: fastx::Reader<R>,
    writer: W,
    primers: &PrimerSet,
    search: SearchConfig,
    filter: FilterConfig,
    threads: usize,
    source_name: &str,
) -> (anyhow::Result<()>, anyhow::Result<SharedOutput<W>>)
where
    R: Read + Send,
    W: Write + Send,
{
    let shared = Arc::new(Mutex::new(SharedOutput::new(writer)));
    let matcher = PrimerMatcher::new(primers.clone(), search);
    let mut processor = AmpliconProcessor::new(matcher, filter, Arc::clone(&shared));

    let process_res = match reader {
        fastx::Reader::Fasta(r) => r.process_parallel(&mut processor, threads),
        fastx::Reader::Fastq(r) => r.process_parallel(&mut processor, threads),
    }
    .with_context(|| format!("Error while processing '{source_name}'"));

    // Drop processor so `shared` has a unique owner before recovering the writer.
    drop(processor);

    let shared_state = Arc::try_unwrap(shared)
        .map_err(|_| anyhow::anyhow!("Internal error: output writer still shared after processing"))
        .and_then(|mutex| {
            mutex
                .into_inner()
                .map_err(|_| anyhow::anyhow!("Output writer lock was poisoned"))
        });

    (process_res, shared_state)
}

/// Process a FASTA or FASTQ file/stdin stream with parallel Sassy primer trimming,
/// filtering, and output compression.
///
/// Auto-detects FASTA (`>`) vs FASTQ (`@`) after transparent decompression and mirrors
/// the input format on output. Rejects `-q` / `min_average_quality` on FASTA input before
/// creating any output file or directory.
pub fn process_fastx(cfg: &PipelineConfig) -> anyhow::Result<Stats> {
    cfg.validate()?;

    // 1. Open, decompress, and detect input format BEFORE touching any output path or directory.
    let decompressed = open_input_reader(&cfg.input)?;
    let source_name = if is_stdio(&cfg.input) {
        "<stdin>".to_string()
    } else {
        cfg.input.display().to_string()
    };
    let fastx_reader = open_fastx_reader(decompressed, &source_name)?;

    // 2. Fail fast if quality filtering is requested on FASTA input.
    if let Some(ref reader) = fastx_reader {
        validate_format_filters(reader.format(), &cfg.filter, &source_name)?;
    }

    // 3. Refuse to truncate input if `-i` and `-o` point to the same file.
    ensure_distinct_files(&cfg.input, &cfg.output)?;

    // 4. Open output encoder only after input and format are validated.
    let output_writer = open_output_writer(cfg)?;

    let Some(reader) = fastx_reader else {
        output_writer.finish().with_context(|| {
            format!(
                "Failed to finalize compressed output '{}'",
                cfg.output.display()
            )
        })?;
        return Ok(Stats::default());
    };

    // 5. Run parallel FASTA/FASTQ parsing & trimming, always finalizing the encoder explicitly.
    let (process_res, shared_state) = run_fastx_reader(
        reader,
        output_writer,
        &cfg.primers,
        cfg.search,
        cfg.filter,
        cfg.threads,
        &source_name,
    );
    let shared_state = shared_state?;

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

/// Trim an uncompressed FASTA or FASTQ stream from an arbitrary reader into a writer in parallel.
///
/// Auto-detects FASTA (`>`) vs FASTQ (`@`) from the first byte and writes trimmed records in the
/// same format. Empty streams (0 bytes) succeed immediately and return zeroed [`Stats`].
///
/// ```
/// use primerpincer::{FilterConfig, PrimerSet, SearchConfig, process_reader_writer};
/// use std::io::Cursor;
///
/// let primers = PrimerSet::new("ACGTACGTTAGCTAGCATGC", "GCTAGCTAGGATCCGAATTC").unwrap();
/// let fasta = b">read1\nACGTACGTTAGCTAGCATGCAAAACCCCGGGGTTTTGAATTCGGATCCTAGCTAGC\n";
/// let (stats, out) = process_reader_writer(
///     Cursor::new(&fasta[..]),
///     Vec::new(),
///     &primers,
///     SearchConfig::default(),
///     FilterConfig::default(),
///     1,
/// )
/// .unwrap();
///
/// assert_eq!(stats.written, 1);
/// assert_eq!(out, b">read1\nAAAACCCCGGGGTTTT\n");
/// ```
pub fn process_reader_writer<R, W>(
    reader: R,
    writer: W,
    primers: &PrimerSet,
    search: SearchConfig,
    filter: FilterConfig,
    threads: usize,
) -> anyhow::Result<(Stats, W)>
where
    R: Read + Send,
    W: Write + Send,
{
    search.validate()?;
    filter.validate()?;
    if threads == 0 {
        bail!("--threads must be at least 1");
    }

    let Some(fastx_reader) = open_fastx_reader(reader, "<stream>")? else {
        return Ok((Stats::default(), writer));
    };
    validate_format_filters(fastx_reader.format(), &filter, "<stream>")?;

    let (process_res, shared_state) = run_fastx_reader(
        fastx_reader,
        writer,
        primers,
        search,
        filter,
        threads,
        "<stream>",
    );
    let shared_state = shared_state?;
    process_res?;

    Ok((shared_state.stats, shared_state.writer))
}
