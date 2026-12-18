//! Output compression selection, extension inference, and explicit-finish writers.

use bzip2::write::BzEncoder;
use flate2::write::GzEncoder;
use gzp::{
    ZWriter,
    deflate::Gzip,
    par::compress::{ParCompress, ParCompressBuilder},
};
use liblzma::write::XzEncoder;
use std::fmt;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Buffer capacity for file/stdout output streams (8 MiB).
pub const IO_BUFFER_SIZE: usize = 8 * 1024 * 1024;

/// Output compression option for the trimmed FASTA/FASTQ stream.
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
#[cfg_attr(feature = "cli", derive(clap::ValueEnum))]
pub enum OutputCompression {
    /// Infer format from the output file extension (.gz, .zst, .bz2, .xz); plain text otherwise or for stdout (-).
    #[default]
    Auto,
    /// No compression; write plain text FASTA/FASTQ.
    #[cfg_attr(feature = "cli", value(alias = "plain", alias = "uncompressed"))]
    None,
    /// Gzip compression (parallel zlib-rs when threads > 1).
    #[cfg_attr(feature = "cli", value(alias = "gz"))]
    Gzip,
    /// Bzip2 compression.
    #[cfg_attr(feature = "cli", value(alias = "bz2", alias = "bzip"))]
    Bzip2,
    /// XZ / LZMA compression.
    #[cfg_attr(feature = "cli", value(alias = "lzma"))]
    Xz,
    /// Zstandard compression (multithreaded when threads > 1).
    #[cfg_attr(feature = "cli", value(alias = "zst"))]
    Zstd,
}

/// Concrete compression codec after resolving [`OutputCompression::Auto`].
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum ResolvedCompression {
    None,
    Gzip,
    Bzip2,
    Xz,
    Zstd,
}

impl OutputCompression {
    /// Resolve `Auto` from the output path's extension; explicit variants pass through unchanged.
    pub fn resolve(self, output_path: &Path) -> ResolvedCompression {
        match self {
            OutputCompression::None => ResolvedCompression::None,
            OutputCompression::Gzip => ResolvedCompression::Gzip,
            OutputCompression::Bzip2 => ResolvedCompression::Bzip2,
            OutputCompression::Xz => ResolvedCompression::Xz,
            OutputCompression::Zstd => ResolvedCompression::Zstd,
            OutputCompression::Auto => {
                if output_path.as_os_str() == "-" {
                    return ResolvedCompression::None;
                }
                match output_path
                    .extension()
                    .and_then(|ext| ext.to_str())
                    .map(|ext| ext.to_ascii_lowercase())
                    .as_deref()
                {
                    Some("gz" | "gzip") => ResolvedCompression::Gzip,
                    Some("zst" | "zstd") => ResolvedCompression::Zstd,
                    Some("bz2" | "bzip2" | "bzip") => ResolvedCompression::Bzip2,
                    Some("xz" | "lzma") => ResolvedCompression::Xz,
                    _ => ResolvedCompression::None,
                }
            }
        }
    }
}

impl fmt::Display for ResolvedCompression {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let name = match self {
            ResolvedCompression::None => "none",
            ResolvedCompression::Gzip => "gzip",
            ResolvedCompression::Bzip2 => "bzip2",
            ResolvedCompression::Xz => "xz",
            ResolvedCompression::Zstd => "zstd",
        };
        f.write_str(name)
    }
}

type BufferedSink = BufWriter<Box<dyn Write + Send>>;

/// Concrete output encoder supporting explicit [`OutputWriter::finish`] so stream trailers
/// and buffered writes never silently swallow I/O errors inside `Drop`.
pub enum OutputWriter {
    Plain(BufferedSink),
    GzipSingle(GzEncoder<BufferedSink>),
    GzipParallel(Box<ParCompress<'static, Gzip, BufferedSink>>),
    Bzip2(BzEncoder<BufferedSink>),
    Xz(XzEncoder<BufferedSink>),
    Zstd(zstd::Encoder<'static, BufferedSink>),
}

impl OutputWriter {
    pub fn new(
        writer: Box<dyn Write + Send>,
        compression: ResolvedCompression,
        threads: usize,
    ) -> io::Result<Self> {
        let buffered = BufWriter::with_capacity(IO_BUFFER_SIZE, writer);
        match compression {
            ResolvedCompression::None => Ok(Self::Plain(buffered)),
            ResolvedCompression::Gzip => {
                if threads <= 1 {
                    Ok(Self::GzipSingle(GzEncoder::new(
                        buffered,
                        flate2::Compression::fast(),
                    )))
                } else {
                    let par = ParCompressBuilder::<Gzip>::new()
                        .num_threads(threads)
                        .map_err(io::Error::other)?
                        .compression_level(gzp::Compression::new(1))
                        .from_writer(buffered);
                    Ok(Self::GzipParallel(Box::new(par)))
                }
            }
            ResolvedCompression::Bzip2 => Ok(Self::Bzip2(BzEncoder::new(
                buffered,
                bzip2::Compression::new(6),
            ))),
            ResolvedCompression::Xz => Ok(Self::Xz(XzEncoder::new(buffered, 6))),
            ResolvedCompression::Zstd => {
                let mut encoder = zstd::Encoder::new(buffered, 3)?;
                if threads > 1 {
                    encoder.multithread(threads.min(u32::MAX as usize) as u32)?;
                }
                Ok(Self::Zstd(encoder))
            }
        }
    }

    /// Write any codec trailer and flush all buffered bytes, propagating all I/O errors.
    pub fn finish(self) -> io::Result<()> {
        let mut buffered = match self {
            Self::Plain(buf) => buf,
            Self::GzipSingle(enc) => enc.finish()?,
            Self::GzipParallel(mut enc) => enc.finish().map_err(io::Error::other)?,
            Self::Bzip2(enc) => enc.finish()?,
            Self::Xz(enc) => enc.finish()?,
            Self::Zstd(enc) => enc.finish()?,
        };
        buffered.flush()
    }
}

impl Write for OutputWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(w) => w.write(buf),
            Self::GzipSingle(w) => w.write(buf),
            Self::GzipParallel(w) => w.write(buf),
            Self::Bzip2(w) => w.write(buf),
            Self::Xz(w) => w.write(buf),
            Self::Zstd(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.flush(),
            Self::GzipSingle(w) => w.flush(),
            Self::GzipParallel(w) => w.flush(),
            Self::Bzip2(w) => w.flush(),
            Self::Xz(w) => w.flush(),
            Self::Zstd(w) => w.flush(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn auto_compression_resolves_extensions_case_insensitively() {
        let cases = [
            ("out.fastq.gz", ResolvedCompression::Gzip),
            ("out.FQ.GZ", ResolvedCompression::Gzip),
            ("out.gzip", ResolvedCompression::Gzip),
            ("out.fastq.zst", ResolvedCompression::Zstd),
            ("out.fastq.zstd", ResolvedCompression::Zstd),
            ("out.fastq.bz2", ResolvedCompression::Bzip2),
            ("out.fastq.xz", ResolvedCompression::Xz),
            ("out.fastq.lzma", ResolvedCompression::Xz),
            ("out.fastq", ResolvedCompression::None),
            ("out", ResolvedCompression::None),
            ("-", ResolvedCompression::None),
        ];
        for (path, expected) in cases {
            assert_eq!(
                OutputCompression::Auto.resolve(Path::new(path)),
                expected,
                "failed for path {path}"
            );
        }
    }

    #[test]
    fn explicit_compression_overrides_extension() {
        assert_eq!(
            OutputCompression::Gzip.resolve(Path::new("out.fastq")),
            ResolvedCompression::Gzip
        );
        assert_eq!(
            OutputCompression::None.resolve(Path::new("out.fastq.gz")),
            ResolvedCompression::None
        );
    }
}
