//! Quality and length filtering for trimmed amplicon reads.

use std::sync::LazyLock;

/// Lookup table mapping every raw ASCII byte to its Phred+33 error probability.
///
/// Bytes below 33 (`!`) clamp to Q0 (error probability `1.0`);
/// bytes above 126 (`~`) clamp to Q93 (`10^-9.3`).
static ERROR_PROB_LUT: LazyLock<[f64; 256]> = LazyLock::new(|| {
    let mut table = [0.0_f64; 256];
    for (byte, slot) in table.iter_mut().enumerate() {
        let q = byte.saturating_sub(33).min(93);
        *slot = 10f64.powf(-(q as f64) / 10.0);
    }
    table
});

/// Relative tolerance guarding IEEE-754 summation drift on reads whose true
/// mean quality equals the threshold (e.g. uniform Q20 reads at `-q 20`).
const QUALITY_EPSILON: f64 = 1.0 + 1e-12;

/// Post-trim size and quality filtering thresholds.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct FilterConfig {
    pub min_len: Option<usize>,
    pub max_len: Option<usize>,
    min_average_quality: Option<f64>,
    max_mean_error_prob: Option<f64>,
}

impl FilterConfig {
    /// Construct a filter configuration.
    ///
    /// A `min_average_quality` of `None` or `<= 0.0` disables quality scanning.
    pub fn new(
        min_len: Option<usize>,
        max_len: Option<usize>,
        min_average_quality: Option<f64>,
    ) -> Self {
        let max_mean_error_prob = min_average_quality
            .filter(|&q| q > 0.0)
            .map(|q| 10f64.powf(-q / 10.0));
        Self {
            min_len,
            max_len,
            min_average_quality,
            max_mean_error_prob,
        }
    }

    /// Configured minimum average Phred quality score, if set.
    #[inline]
    pub fn min_average_quality(&self) -> Option<f64> {
        self.min_average_quality
    }

    /// Validate length bounds and quality threshold.
    pub fn validate(&self) -> anyhow::Result<()> {
        if let (Some(min), Some(max)) = (self.min_len, self.max_len)
            && min > max
        {
            anyhow::bail!("--min-length ({min}) cannot be greater than --max-length ({max})");
        }
        if let Some(q) = self.min_average_quality
            && (!q.is_finite() || !(0.0..=93.0).contains(&q))
        {
            anyhow::bail!("--min-average-quality must be a finite value in [0.0, 93.0], got {q}");
        }
        Ok(())
    }

    /// Inclusive length check after primer trimming.
    #[inline]
    pub fn passes_size(&self, len: usize) -> bool {
        self.min_len.is_none_or(|min| len >= min) && self.max_len.is_none_or(|max| len <= max)
    }

    /// Mean Phred+33 quality check in error-probability space (matching `chopper`).
    ///
    /// Compares `sum_err <= len * max_err * (1 + 1e-12)` directly to avoid per-read
    /// `log10()` calls and eliminate ULP accumulation drift on exact-threshold reads.
    #[inline]
    pub fn passes_quality(&self, qual: &[u8]) -> bool {
        let Some(max_err) = self.max_mean_error_prob else {
            return true;
        };
        if qual.is_empty() {
            return false;
        }
        let lut = &*ERROR_PROB_LUT;
        let sum_err: f64 = qual.iter().map(|&b| lut[b as usize]).sum();
        sum_err <= (qual.len() as f64) * max_err * QUALITY_EPSILON
    }
}

/// Compute the mean Phred+33 quality score of a quality byte slice in error-probability space.
pub fn mean_phred_score(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    let lut = &*ERROR_PROB_LUT;
    let sum_err: f64 = qual.iter().map(|&b| lut[b as usize]).sum();
    let mean_err = sum_err / (qual.len() as f64);
    if mean_err >= 1.0 {
        0.0
    } else if mean_err <= 0.0 {
        93.0
    } else {
        -10.0 * mean_err.log10()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn size_filter_is_inclusive() {
        let cfg = FilterConfig::new(Some(100), Some(200), None);
        assert!(!cfg.passes_size(99));
        assert!(cfg.passes_size(100));
        assert!(cfg.passes_size(150));
        assert!(cfg.passes_size(200));
        assert!(!cfg.passes_size(201));
    }

    #[test]
    fn uniform_q20_and_q10_never_fail_exact_threshold_due_to_fp_drift() {
        let q20_cfg = FilterConfig::new(None, None, Some(20.0));
        let q10_cfg = FilterConfig::new(None, None, Some(10.0));
        let q20_byte = b'!' + 20; // '5'
        let q10_byte = b'!' + 10; // '+'

        let mut buf = Vec::with_capacity(5000);
        for len in 1..=5000 {
            buf.resize(len, q20_byte);
            assert!(
                q20_cfg.passes_quality(&buf),
                "uniform Q20 failed at len={len}"
            );
        }

        buf.clear();
        for len in 1..=5000 {
            buf.resize(len, q10_byte);
            assert!(
                q10_cfg.passes_quality(&buf),
                "uniform Q10 failed at len={len}"
            );
        }
    }

    #[test]
    fn quality_filter_uses_error_probability_space_not_arithmetic_mean() {
        // Half Q2 (err=0.63096) and half Q40 (err=0.0001):
        // arithmetic mean = 21.0, error-prob mean ≈ 5.01
        let qual = [b'!' + 2, b'!' + 40];
        let q = mean_phred_score(&qual);
        assert!(q > 4.9 && q < 5.1, "expected ~5.0, got {q}");

        assert!(FilterConfig::new(None, None, Some(5.0)).passes_quality(&qual));
        assert!(!FilterConfig::new(None, None, Some(10.0)).passes_quality(&qual));
    }

    #[test]
    fn quality_edge_cases() {
        // Disabled or threshold == 0.0 skips scan and passes
        assert!(FilterConfig::new(None, None, None).passes_quality(b""));
        assert!(FilterConfig::new(None, None, Some(0.0)).passes_quality(b"!!!!"));
        // Active threshold rejects empty slices
        assert!(!FilterConfig::new(None, None, Some(1.0)).passes_quality(b""));
        // Bytes below 33 clamp to Q0; bytes above 126 clamp to Q93
        assert!(!FilterConfig::new(None, None, Some(1.0)).passes_quality(&[0, 10, 32]));
        assert!(FilterConfig::new(None, None, Some(93.0)).passes_quality(&[126, 200, 255]));
    }
}
