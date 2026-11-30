//! Command-line interface definition and upfront argument validation.

use crate::compression::{OutputCompression, ResolvedCompression};
use crate::filter::FilterConfig;
use crate::primer::{DEFAULT_MAX_N_FRAC, PrimerSet, SearchConfig};
use anyhow::bail;
use clap::Parser;
use std::path::PathBuf;

/// PrimerPincer — rapid identification and removal of paired primers from long-read amplicons.
#[derive(Parser, Debug)]
#[command(
    author = "Maurice Barrett",
    version = env!("CARGO_PKG_VERSION"),
    about = "PrimerPincer - a CLI tool for the rapid identification and removal of paired primers from long-read amplicons",
    long_about = None
)]
pub struct Cli {
    /// Input FASTQ file (supports .gz, .zst, .bz2, .xz, plain FASTQ, or '-' for stdin)
    #[arg(short = 'i', long = "input", value_name = "FILE", required = true)]
    pub input: PathBuf,

    /// Output FASTQ file (use '-' for stdout)
    #[arg(short = 'o', long = "output", value_name = "FILE", required = true)]
    pub output: PathBuf,

    /// Forward primer sequence (5' to 3' orientation, IUPAC codes supported)
    #[arg(
        short = 'f',
        long = "forward",
        value_name = "SEQUENCE",
        required = true
    )]
    pub forward_primer: String,

    /// Reverse primer sequence (5' to 3' orientation, IUPAC codes supported)
    #[arg(
        short = 'r',
        long = "reverse",
        value_name = "SEQUENCE",
        required = true
    )]
    pub reverse_primer: String,

    /// Maximum allowed error rate in primer matching as a fraction in [0.0, 1.0) (e.g. 0.15 for 15%)
    #[arg(
        short = 'e',
        long = "error-rate",
        value_name = "FLOAT",
        default_value_t = 0.15
    )]
    pub error_rate: f64,

    /// Number of bases to search for primers at the 5' and 3' ends of each read
    #[arg(
        short = 'w',
        long = "window-size",
        value_name = "INT",
        default_value_t = 100
    )]
    pub window_size: usize,

    /// Minimum overlap length for truncated primers at read ends (cutadapt -O)
    #[arg(
        short = 'O',
        long = "overlap",
        value_name = "MINLENGTH",
        default_value_t = 6
    )]
    pub overlap: usize,

    /// Number of worker threads to use
    #[arg(short = 't', long = "threads", value_name = "INT", default_value_t = 4)]
    pub threads: usize,

    /// Output compression format ('auto' infers from output file extension)
    #[arg(
        short = 'c',
        long = "compression",
        value_enum,
        default_value_t = OutputCompression::Auto
    )]
    pub compression: OutputCompression,

    /// Minimum read length after trimming (inclusive)
    #[arg(short = 'm', long = "min-length", value_name = "INT")]
    pub min_length: Option<usize>,

    /// Maximum read length after trimming (inclusive)
    #[arg(short = 'M', long = "max-length", value_name = "INT")]
    pub max_length: Option<usize>,

    /// Minimum average Phred quality score after trimming (0.0 to 93.0)
    #[arg(short = 'q', long = "min-average-quality", value_name = "FLOAT")]
    pub min_average_quality: Option<f64>,

    /// Suppress progress and QC summary output on stderr
    #[arg(short = 'Q', long = "quiet")]
    pub quiet: bool,
}

/// Validated runtime configuration derived from [`Cli`].
#[derive(Debug, Clone)]
pub struct RunConfig {
    pub input: PathBuf,
    pub output: PathBuf,
    pub primers: PrimerSet,
    pub search: SearchConfig,
    pub filter: FilterConfig,
    pub min_average_quality: Option<f64>,
    pub threads: usize,
    pub requested_compression: OutputCompression,
    pub compression: ResolvedCompression,
    pub quiet: bool,
}

impl TryFrom<Cli> for RunConfig {
    type Error = anyhow::Error;

    fn try_from(cli: Cli) -> anyhow::Result<Self> {
        if !cli.error_rate.is_finite() || cli.error_rate < 0.0 || cli.error_rate >= 1.0 {
            if cli.error_rate >= 1.0 {
                bail!(
                    "--error-rate must be in [0.0, 1.0), got {} (pass a fraction like 0.15, not a percentage)",
                    cli.error_rate
                );
            }
            bail!(
                "--error-rate must be a finite number in [0.0, 1.0), got {}",
                cli.error_rate
            );
        }

        if cli.window_size == 0 {
            bail!("--window-size must be at least 1");
        }
        if cli.overlap == 0 {
            bail!("--overlap must be at least 1");
        }
        if cli.threads == 0 {
            bail!("--threads must be at least 1");
        }

        if let (Some(min), Some(max)) = (cli.min_length, cli.max_length)
            && min > max
        {
            bail!("--min-length ({min}) cannot be greater than --max-length ({max})");
        }

        if let Some(q) = cli.min_average_quality
            && (!q.is_finite() || !(0.0..=93.0).contains(&q))
        {
            bail!("--min-average-quality must be a finite value in [0.0, 93.0], got {q}");
        }

        let primers = PrimerSet::new(&cli.forward_primer, &cli.reverse_primer)?;
        let compression = cli.compression.resolve(&cli.output);

        Ok(Self {
            input: cli.input,
            output: cli.output,
            primers,
            search: SearchConfig {
                error_rate: cli.error_rate,
                window: cli.window_size,
                min_overlap: cli.overlap,
                max_n_frac: DEFAULT_MAX_N_FRAC,
            },
            filter: FilterConfig::new(cli.min_length, cli.max_length, cli.min_average_quality),
            min_average_quality: cli.min_average_quality,
            threads: cli.threads,
            requested_compression: cli.compression,
            compression,
            quiet: cli.quiet,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn valid_cli() -> Cli {
        Cli {
            input: PathBuf::from("in.fastq.gz"),
            output: PathBuf::from("out.fastq.gz"),
            forward_primer: "AGRGTTYGATYMTGGCTCAG".to_string(),
            reverse_primer: "RGYTACCTTGTTACGACTT".to_string(),
            error_rate: 0.15,
            window_size: 100,
            overlap: 6,
            threads: 4,
            compression: OutputCompression::Auto,
            min_length: Some(1000),
            max_length: Some(2000),
            min_average_quality: Some(20.0),
            quiet: false,
        }
    }

    #[test]
    fn valid_config_parses_and_resolves_auto_compression() {
        let cfg = RunConfig::try_from(valid_cli()).unwrap();
        assert_eq!(cfg.compression, ResolvedCompression::Gzip);
    }

    #[test]
    fn rejects_invalid_error_rates() {
        for bad in [-0.1, 1.0, 15.0, f64::NAN, f64::INFINITY] {
            let mut cli = valid_cli();
            cli.error_rate = bad;
            assert!(RunConfig::try_from(cli).is_err(), "should reject -e {bad}");
        }
    }

    #[test]
    fn rejects_zero_window_overlap_and_threads() {
        let mut c1 = valid_cli();
        c1.window_size = 0;
        assert!(RunConfig::try_from(c1).is_err());

        let mut c2 = valid_cli();
        c2.overlap = 0;
        assert!(RunConfig::try_from(c2).is_err());

        let mut c3 = valid_cli();
        c3.threads = 0;
        assert!(RunConfig::try_from(c3).is_err());
    }

    #[test]
    fn rejects_inverted_length_bounds_and_invalid_quality() {
        let mut c1 = valid_cli();
        c1.min_length = Some(2000);
        c1.max_length = Some(1000);
        assert!(RunConfig::try_from(c1).is_err());

        for bad_q in [-1.0, 93.1, f64::NAN, f64::INFINITY] {
            let mut c = valid_cli();
            c.min_average_quality = Some(bad_q);
            assert!(RunConfig::try_from(c).is_err(), "should reject -q {bad_q}");
        }
    }
}
