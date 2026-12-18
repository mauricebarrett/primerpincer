//! PrimerPincer — SIMD approximate paired-primer trimming for long-read FASTA/FASTQ amplicons.
//!
//! # Core in-memory usage
//!
//! Disable default features to depend only on `sassy` + `anyhow` (no `clap`, `paraseq`,
//! or compression libraries):
//!
//! ```toml
//! [dependencies]
//! primerpincer = { version = "0.8", default-features = false, features = ["scalar"] }
//! ```
//!
//! ```
//! use primerpincer::{PrimerMatcher, PrimerSet, SearchConfig};
//!
//! let primers = PrimerSet::new("AGRGTTYGATYMTGGCTCAG", "RGYTACCTTGTTACGACTT").unwrap();
//! let mut matcher = PrimerMatcher::new(primers, SearchConfig::default());
//!
//! let read = b"AGAGTTTGATCATGGCTCAGACGTACGTACGTAAGTCGTAACAAGGTAACC";
//! let region = matcher.search_primers(read).unwrap();
//! assert!(!region.reverse_complement);
//! assert_eq!(&read[region.start..region.end], b"ACGTACGTACGT");
//! ```
//!
//! # Parallel FASTA/FASTQ file and stream I/O (`io` feature)
//!
//! Enable `features = ["io"]` for `process_fastx`, `process_reader_writer`,
//! `PipelineConfig`, `AmpliconProcessor`, `Stats`, and multi-codec output compression
//! in the `compression` module.

pub mod filter;
pub mod primer;

#[cfg(feature = "io")]
pub mod compression;
#[cfg(feature = "io")]
pub mod io;
#[cfg(feature = "io")]
pub mod processor;

pub use filter::{FilterConfig, mean_phred_score};
pub use primer::{
    DEFAULT_MAX_N_FRAC, PrimerMatcher, PrimerSet, SearchConfig, TrimRegion, is_valid_iupac,
    reverse_complement, reverse_complement_into,
};

#[cfg(feature = "io")]
pub use compression::{OutputCompression, OutputWriter, ResolvedCompression};
#[cfg(feature = "io")]
pub use io::{PipelineConfig, process_fastx, process_reader_writer};
#[cfg(feature = "io")]
pub use processor::{AmpliconProcessor, SeqFormat, SharedOutput, Stats};
