mod cli;
mod compression;
mod filter;
mod io;
mod primer;
mod processor;

use clap::Parser;
use cli::{Cli, RunConfig};
use compression::OutputCompression;
use io::process_fastq;
use std::path::Path;

fn display_path(path: &Path, stdio_label: &str) -> String {
    if path.as_os_str() == "-" {
        stdio_label.to_string()
    } else {
        path.display().to_string()
    }
}

fn format_opt<T: ToString>(val: Option<T>) -> String {
    val.map_or_else(|| "not set".to_string(), |v| v.to_string())
}

fn main() -> anyhow::Result<()> {
    let args = Cli::parse();
    let cfg = RunConfig::try_from(args)?;

    if !cfg.quiet {
        eprintln!(
            "🦀 PrimerPincer v{} — starting primer trimming (Sassy)",
            env!("CARGO_PKG_VERSION")
        );

        #[cfg(all(target_arch = "x86_64", not(target_feature = "avx2")))]
        eprintln!(
            "⚠️  Built without AVX2 SIMD; for maximum speed install a prebuilt release binary or rebuild with RUSTFLAGS=\"-C target-cpu=native\"."
        );

        let compression_label = if cfg.requested_compression == OutputCompression::Auto {
            format!("{} (auto)", cfg.compression)
        } else {
            cfg.compression.to_string()
        };

        eprintln!("Input FASTQ: {}", display_path(&cfg.input, "<stdin>"));
        eprintln!("Output FASTQ: {}", display_path(&cfg.output, "<stdout>"));
        eprintln!(
            "Forward primer: {}",
            String::from_utf8_lossy(&cfg.primers.forward)
        );
        eprintln!(
            "Reverse primer: {}",
            String::from_utf8_lossy(&cfg.primers.reverse)
        );
        eprintln!("Maximum error rate: {:.1}%", cfg.search.error_rate * 100.0);
        eprintln!("Window size: {}", cfg.search.window);
        eprintln!("Minimum overlap: {}", cfg.search.min_overlap);
        eprintln!("Threads: {}", cfg.threads);
        eprintln!("Output compression: {compression_label}");
        eprintln!("Min length: {}", format_opt(cfg.filter.min_len));
        eprintln!("Max length: {}", format_opt(cfg.filter.max_len));
        eprintln!(
            "Min average quality: {}",
            format_opt(cfg.min_average_quality)
        );
    }

    let stats = process_fastq(&cfg)?;

    if !cfg.quiet {
        let retained_pct = if stats.input > 0 {
            (stats.written as f64 / stats.input as f64) * 100.0
        } else {
            0.0
        };
        let fwd_oriented = stats.written.saturating_sub(stats.rc_oriented);
        eprintln!(
            "QC — reads: input={}, post-trim={}, post-size={}, post-quality={}, written={} ({:.1}% retained; fwd={}, rc={})",
            stats.input,
            stats.trimmed,
            stats.post_size(),
            stats.post_quality(),
            stats.written,
            retained_pct,
            fwd_oriented,
            stats.rc_oriented,
        );
        eprintln!("✅ Primer trimming complete!");
    }

    Ok(())
}
