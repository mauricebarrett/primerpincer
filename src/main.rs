mod cli;

use clap::Parser;
use cli::{Cli, RunConfig};
use primerpincer::{OutputCompression, process_fastx};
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
    let pipeline = &cfg.pipeline;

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
            format!("{} (auto)", pipeline.compression)
        } else {
            pipeline.compression.to_string()
        };

        eprintln!("Input: {}", display_path(&pipeline.input, "<stdin>"));
        eprintln!("Output: {}", display_path(&pipeline.output, "<stdout>"));
        eprintln!(
            "Forward primer: {}",
            String::from_utf8_lossy(&pipeline.primers.forward)
        );
        eprintln!(
            "Reverse primer: {}",
            String::from_utf8_lossy(&pipeline.primers.reverse)
        );
        eprintln!(
            "Maximum error rate: {:.1}%",
            pipeline.search.error_rate * 100.0
        );
        eprintln!("Window size: {}", pipeline.search.window);
        eprintln!("Minimum overlap: {}", pipeline.search.min_overlap);
        eprintln!("Threads: {}", pipeline.threads);
        eprintln!("Output compression: {compression_label}");
        eprintln!("Min length: {}", format_opt(pipeline.filter.min_len));
        eprintln!("Max length: {}", format_opt(pipeline.filter.max_len));
        eprintln!(
            "Min average quality: {}",
            format_opt(pipeline.filter.min_average_quality())
        );
    }

    let stats = process_fastx(pipeline)?;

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
