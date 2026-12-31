//! Primer validation, reverse complementation, and Sassy-powered paired primer search.

use anyhow::bail;
use sassy::{Match, Searcher, profiles::Iupac};

/// Default maximum fraction of ambiguous `N` bases tolerated inside a matched primer region.
pub const DEFAULT_MAX_N_FRAC: f32 = 0.5;

/// Overhang cost per overhanging base passed to `sassy::Searcher::new_fwd_with_overhang`.
const OVERHANG_ALPHA: f32 = 0.5;

/// Compile-time lookup table mapping ASCII IUPAC nucleotides (upper or lower) to their
/// uppercase reverse-complement equivalents. Unrecognized bytes map to `b'N'`.
const COMPLEMENT_TABLE: [u8; 256] = build_complement_table();

const fn build_complement_table() -> [u8; 256] {
    let mut table = [b'N'; 256];

    let pairs: &[(u8, u8)] = &[
        (b'A', b'T'),
        (b'T', b'A'),
        (b'C', b'G'),
        (b'G', b'C'),
        (b'N', b'N'),
        // IUPAC ambiguity codes
        (b'R', b'Y'), // A/G <-> C/T
        (b'Y', b'R'),
        (b'M', b'K'), // A/C <-> G/T
        (b'K', b'M'),
        (b'S', b'S'), // C/G (self-complement)
        (b'W', b'W'), // A/T (self-complement)
        (b'B', b'V'), // C/G/T <-> A/C/G
        (b'V', b'B'),
        (b'D', b'H'), // A/G/T <-> A/C/T
        (b'H', b'D'),
    ];

    let mut i = 0;
    while i < pairs.len() {
        let (base, comp) = pairs[i];
        table[base as usize] = comp;
        table[base.to_ascii_lowercase() as usize] = comp;
        i += 1;
    }

    table
}

/// Returns true if `byte` is a valid ASCII IUPAC DNA nucleotide code (case-insensitive).
#[inline]
pub const fn is_valid_iupac(byte: u8) -> bool {
    matches!(
        byte.to_ascii_uppercase(),
        b'A' | b'C'
            | b'G'
            | b'T'
            | b'R'
            | b'Y'
            | b'M'
            | b'K'
            | b'S'
            | b'W'
            | b'B'
            | b'D'
            | b'H'
            | b'V'
            | b'N'
    )
}

/// Write the reverse complement of `seq` into `out` (reusing its allocation).
#[inline]
pub fn reverse_complement_into(seq: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(seq.len());
    out.extend(seq.iter().rev().map(|&b| COMPLEMENT_TABLE[b as usize]));
}

/// Allocate and return the uppercase reverse complement of `seq`.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    reverse_complement_into(seq, &mut out);
    out
}

/// Validated uppercase primer pair together with precomputed reverse complements.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PrimerSet {
    pub forward: Vec<u8>,
    pub reverse: Vec<u8>,
    pub forward_rc: Vec<u8>,
    pub reverse_rc: Vec<u8>,
}

impl PrimerSet {
    /// Validate and normalize forward and reverse primer sequences (5' -> 3').
    pub fn new(forward: &str, reverse: &str) -> anyhow::Result<Self> {
        let forward = validate_primer("Forward", forward)?;
        let reverse = validate_primer("Reverse", reverse)?;
        let forward_rc = reverse_complement(&forward);
        let reverse_rc = reverse_complement(&reverse);
        Ok(Self {
            forward,
            reverse,
            forward_rc,
            reverse_rc,
        })
    }

    #[inline]
    fn get(&self, role: PrimerRole) -> &[u8] {
        match role {
            PrimerRole::Forward => &self.forward,
            PrimerRole::Reverse => &self.reverse,
            PrimerRole::ForwardRc => &self.forward_rc,
            PrimerRole::ReverseRc => &self.reverse_rc,
        }
    }
}

fn validate_primer(label: &str, seq: &str) -> anyhow::Result<Vec<u8>> {
    if seq.is_empty() {
        bail!("{label} primer sequence cannot be empty");
    }
    if let Some(ch) = seq
        .chars()
        .find(|c| !c.is_ascii() || !is_valid_iupac(*c as u8))
    {
        bail!(
            "{label} primer contains invalid nucleotide character '{ch}'; expected IUPAC DNA codes (ACGTRYSWKMBDHVN)"
        );
    }
    Ok(seq.bytes().map(|b| b.to_ascii_uppercase()).collect())
}

/// Parameters controlling Sassy paired primer matching.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SearchConfig {
    pub error_rate: f64,
    pub window: usize,
    pub min_overlap: usize,
    pub max_n_frac: f32,
}

impl Default for SearchConfig {
    fn default() -> Self {
        Self {
            error_rate: 0.15,
            window: 100,
            min_overlap: 6,
            max_n_frac: DEFAULT_MAX_N_FRAC,
        }
    }
}

impl SearchConfig {
    /// Validate search parameters before running primer matching.
    pub fn validate(&self) -> anyhow::Result<()> {
        if !self.error_rate.is_finite() || self.error_rate < 0.0 || self.error_rate >= 1.0 {
            if self.error_rate >= 1.0 {
                bail!(
                    "--error-rate must be in [0.0, 1.0), got {} (pass a fraction like 0.15, not a percentage)",
                    self.error_rate
                );
            }
            bail!(
                "--error-rate must be a finite number in [0.0, 1.0), got {}",
                self.error_rate
            );
        }
        if self.window == 0 {
            bail!("--window-size must be at least 1");
        }
        if self.min_overlap == 0 {
            bail!("--overlap must be at least 1");
        }
        if !self.max_n_frac.is_finite() || !(0.0..=1.0).contains(&self.max_n_frac) {
            bail!(
                "max_n_frac must be a finite value in [0.0, 1.0], got {}",
                self.max_n_frac
            );
        }
        Ok(())
    }
}

/// Trimmed half-open coordinates `[start, end)` within a read and its orientation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TrimRegion {
    pub start: usize,
    pub end: usize,
    pub reverse_complement: bool,
}

#[derive(Clone, Copy)]
enum PrimerRole {
    Forward,
    Reverse,
    ForwardRc,
    ReverseRc,
}

#[derive(Clone, Copy)]
enum ReadEnd {
    FivePrime,
    ThreePrime,
}

#[derive(Clone, Copy, Debug)]
struct CandidateMatch {
    text_start: usize,
    text_end: usize,
    aligned_pat_len: usize,
    interior_edits: usize,
}

impl CandidateMatch {
    /// Returns true if `self` is strictly better than `other`:
    /// 1. Lower interior error rate (`edits / aligned_pat_len`, exact integer comparison)
    /// 2. Longer aligned primer length (prefers full-length primer over truncated overhang)
    /// 3. Fewer interior edits
    #[inline]
    fn is_better_than(&self, other: &Self) -> bool {
        let lhs = self.interior_edits * other.aligned_pat_len;
        let rhs = other.interior_edits * self.aligned_pat_len;
        if lhs != rhs {
            return lhs < rhs;
        }
        if self.aligned_pat_len != other.aligned_pat_len {
            return self.aligned_pat_len > other.aligned_pat_len;
        }
        self.interior_edits < other.interior_edits
    }
}

#[derive(Clone, Copy, Debug)]
struct PairedMatch {
    start: usize,
    end: usize,
    total_edits: usize,
    total_aligned_len: usize,
}

impl PairedMatch {
    /// Returns true if `self` is strictly better than `other`:
    /// 1. Lower combined error rate (`total_edits / total_aligned_len`)
    /// 2. Longer combined aligned primer length (prefers full-length over short overhangs)
    /// 3. Fewer combined interior edits
    #[inline]
    fn is_better_than(&self, other: &Self) -> bool {
        let lhs = self.total_edits * other.total_aligned_len;
        let rhs = other.total_edits * self.total_aligned_len;
        if lhs != rhs {
            return lhs < rhs;
        }
        if self.total_aligned_len != other.total_aligned_len {
            return self.total_aligned_len > other.total_aligned_len;
        }
        self.total_edits < other.total_edits
    }
}

/// Exact count of non-match alignment operations (substitutions, insertions, deletions)
/// inside the aligned portion of a `sassy::Match`, excluding overhang penalties.
#[inline]
fn interior_edits_from_cigar(m: &Match) -> usize {
    m.cigar
        .ops
        .iter()
        .map(|elem| (elem.op.edit_cost() as usize) * (elem.cnt as usize))
        .sum()
}

/// Maximum interior edits possible for a primer of length `primer_len` at `error_rate`.
#[inline]
fn max_interior_edits(primer_len: usize, error_rate: f64) -> usize {
    ((primer_len as f64) * error_rate + 1e-12).floor() as usize
}

/// Thread-local paired primer matcher backed by reusable `sassy::Searcher<Iupac>` instances.
///
/// Cloning produces an independent matcher per `paraseq` worker thread with its own cached
/// DP buffers and zero lock contention.
#[derive(Clone)]
pub struct PrimerMatcher {
    primers: PrimerSet,
    config: SearchConfig,
    full_searcher: Searcher<Iupac>,
    overhang_searcher: Searcher<Iupac>,
}

impl PrimerMatcher {
    pub fn new(primers: PrimerSet, config: SearchConfig) -> Self {
        let full_searcher = Searcher::<Iupac>::new_fwd().with_max_n_frac(config.max_n_frac);
        let overhang_searcher = Searcher::<Iupac>::new_fwd_with_overhang(OVERHANG_ALPHA)
            .with_max_n_frac(config.max_n_frac);
        Self {
            primers,
            config,
            full_searcher,
            overhang_searcher,
        }
    }

    /// Locate a valid paired primer match and return half-open `[start, end)` trim coordinates.
    ///
    /// - Scenario 1 (forward read): `forward` at 5' end and `reverse_rc` at 3' end.
    /// - Scenario 2 (reverse-strand read): `reverse` at 5' end and `forward_rc` at 3' end
    ///   (sets `reverse_complement = true`).
    ///
    /// Fast-exits on an unmistakable Scenario 1 match (both primers full-length with at most 1
    /// combined edit); otherwise compares both orientations and picks the lower-error pair
    /// (preferring forward orientation on ties).
    pub fn search_primers(&mut self, read: &[u8]) -> Option<TrimRegion> {
        if read.is_empty() {
            return None;
        }
        let full_pair_len = self.primers.forward.len() + self.primers.reverse_rc.len();
        let fwd = self.find_pair(read, PrimerRole::Forward, PrimerRole::ReverseRc);
        if let Some(f) = fwd
            && f.total_edits <= 1
            && f.total_aligned_len == full_pair_len
        {
            return Some(TrimRegion {
                start: f.start,
                end: f.end,
                reverse_complement: false,
            });
        }

        let rev = self.find_pair(read, PrimerRole::Reverse, PrimerRole::ForwardRc);
        match (fwd, rev) {
            (Some(f), Some(r)) if r.is_better_than(&f) => Some(TrimRegion {
                start: r.start,
                end: r.end,
                reverse_complement: true,
            }),
            (Some(f), _) => Some(TrimRegion {
                start: f.start,
                end: f.end,
                reverse_complement: false,
            }),
            (None, Some(r)) => Some(TrimRegion {
                start: r.start,
                end: r.end,
                reverse_complement: true,
            }),
            (None, None) => None,
        }
    }

    fn find_pair(
        &mut self,
        read: &[u8],
        five_role: PrimerRole,
        three_role: PrimerRole,
    ) -> Option<PairedMatch> {
        let five = self.find_primer(read, five_role, ReadEnd::FivePrime)?;
        let three = self.find_primer(read, three_role, ReadEnd::ThreePrime)?;
        (five.text_end < three.text_start).then_some(PairedMatch {
            start: five.text_end,
            end: three.text_start,
            total_edits: five.interior_edits + three.interior_edits,
            total_aligned_len: five.aligned_pat_len + three.aligned_pat_len,
        })
    }

    fn find_primer(
        &mut self,
        read: &[u8],
        role: PrimerRole,
        end: ReadEnd,
    ) -> Option<CandidateMatch> {
        let primer = self.primers.get(role);
        let primer_len = primer.len();
        let window = self.config.window.min(read.len());
        let min_overlap = self.config.min_overlap.min(primer_len);
        let max_edits = max_interior_edits(primer_len, self.config.error_rate);

        let (region, region_offset) = match end {
            ReadEnd::FivePrime => (&read[..window], 0),
            ReadEnd::ThreePrime => {
                let offset = read.len() - window;
                (&read[offset..], offset)
            }
        };

        // Stage 1: Full-length search across the search window (no overhang -> zero interior-cutoff bugs).
        let mut best = self
            .full_searcher
            .search(primer, region, max_edits)
            .into_iter()
            .filter_map(|m| {
                self.validate_candidate(&m, primer_len, min_overlap, region_offset, false)
            })
            .reduce(|acc, c| if c.is_better_than(&acc) { c } else { acc });

        // Fast exit if we already found an exact full-length match (cannot be beaten by any overhang).
        if matches!(best, Some(c) if c.interior_edits == 0 && c.aligned_pat_len == primer_len) {
            return best;
        }

        // Stage 2: True read-end truncated-primer search when partial overlaps are permitted.
        if min_overlap < primer_len {
            let edge_len = (primer_len + max_edits).min(window);
            let (edge_slice, edge_offset) = match end {
                ReadEnd::FivePrime => (&read[..edge_len], 0),
                ReadEnd::ThreePrime => {
                    let offset = read.len() - edge_len;
                    (&read[offset..], offset)
                }
            };

            let max_overhang = primer_len - min_overlap;
            let overhang_cost_bound = ((max_overhang as f32) * OVERHANG_ALPHA).ceil() as usize;
            let overhang_k = max_edits + overhang_cost_bound;

            for m in self
                .overhang_searcher
                .search_all(primer, edge_slice, overhang_k)
            {
                // Enforce strict true-read-end overhang invariants:
                // - 5' truncated primer must touch read index 0 and align through primer end.
                // - 3' truncated primer must touch read end and align from primer index 0.
                let valid_boundary = match end {
                    ReadEnd::FivePrime => {
                        m.pattern_start > 0 && m.pattern_end == primer_len && m.text_start == 0
                    }
                    ReadEnd::ThreePrime => {
                        m.pattern_start == 0
                            && m.pattern_end < primer_len
                            && m.text_end == edge_slice.len()
                    }
                };
                if !valid_boundary {
                    continue;
                }

                if let Some(cand) =
                    self.validate_candidate(&m, primer_len, min_overlap, edge_offset, true)
                {
                    best = match best {
                        Some(prev) if !cand.is_better_than(&prev) => Some(prev),
                        _ => Some(cand),
                    };
                }
            }
        }

        best
    }

    fn validate_candidate(
        &self,
        m: &Match,
        primer_len: usize,
        min_overlap: usize,
        offset: usize,
        is_overhang: bool,
    ) -> Option<CandidateMatch> {
        if !is_overhang && (m.pattern_start != 0 || m.pattern_end != primer_len) {
            return None;
        }
        let aligned_pat_len = m.pattern_end.saturating_sub(m.pattern_start);
        if aligned_pat_len < min_overlap || m.text_end <= m.text_start {
            return None;
        }

        let interior_edits = interior_edits_from_cigar(m);
        if (interior_edits as f64) > (aligned_pat_len as f64) * self.config.error_rate + 1e-12 {
            return None;
        }

        Some(CandidateMatch {
            text_start: offset + m.text_start,
            text_end: offset + m.text_end,
            aligned_pat_len,
            interior_edits,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FWD_27F: &str = "AGRGTTYGATYMTGGCTCAG";
    const REV_1492R: &str = "RGYTACCTTGTTACGACTT";

    fn default_config() -> SearchConfig {
        SearchConfig {
            error_rate: 0.15,
            window: 100,
            min_overlap: 6,
            max_n_frac: DEFAULT_MAX_N_FRAC,
        }
    }

    #[test]
    fn reverse_complement_handles_all_iupac_codes_and_is_involution() {
        let all_iupac = b"ACGTRYSWKMBDHVN";
        let expected_rc = b"NBDHVKMWSRYACGT";
        assert_eq!(reverse_complement(all_iupac), expected_rc);
        assert_eq!(reverse_complement(expected_rc), all_iupac);
        assert_eq!(reverse_complement(b"acgtryswkmbdhvn"), expected_rc);
    }

    #[test]
    fn primer_validation_rejects_empty_and_non_iupac() {
        assert!(PrimerSet::new("", "ACGT").is_err());
        assert!(PrimerSet::new("ACGT", "").is_err());
        assert!(PrimerSet::new("ACGTX", "ACGT").is_err());
        assert!(PrimerSet::new("ACGT", "ACG U").is_err());

        let set = PrimerSet::new("agrgttygatymtggctcag", "rgytaccttgttacgactt").unwrap();
        assert_eq!(set.forward, FWD_27F.as_bytes());
        assert_eq!(set.reverse, REV_1492R.as_bytes());
    }

    #[test]
    fn scenario1_and_scenario2_exact_and_iupac_trimming() {
        let primers = PrimerSet::new(FWD_27F, REV_1492R).unwrap();
        let mut matcher = PrimerMatcher::new(primers, default_config());

        let fwd_concrete = b"AGAGTTTGATCATGGCTCAG";
        let rev_concrete = b"GGTTACCTTGTTACGACTT";
        let rev_rc_concrete = reverse_complement(rev_concrete);
        let amplicon = b"CGTACGTACGTAGCTAGCTAGCTAGCTACGATCGATCGATCGA";

        // Scenario 1: [5' padding] + fwd + amplicon + rev_rc + [3' padding]
        let mut read_fwd = Vec::new();
        read_fwd.extend_from_slice(b"TTTT");
        read_fwd.extend_from_slice(fwd_concrete);
        read_fwd.extend_from_slice(amplicon);
        read_fwd.extend_from_slice(&rev_rc_concrete);
        read_fwd.extend_from_slice(b"AAAA");

        let region = matcher.search_primers(&read_fwd).expect("scenario 1 match");
        assert!(!region.reverse_complement);
        assert_eq!(&read_fwd[region.start..region.end], amplicon);

        // Scenario 2: reverse complement of the entire read
        let read_rev = reverse_complement(&read_fwd);
        let region2 = matcher.search_primers(&read_rev).expect("scenario 2 match");
        assert!(region2.reverse_complement);
        assert_eq!(
            reverse_complement(&read_rev[region2.start..region2.end]),
            amplicon
        );
    }

    #[test]
    fn lowercase_read_and_indels_and_mismatches_match() {
        let primers = PrimerSet::new("ACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCA").unwrap();
        let mut matcher = PrimerMatcher::new(primers, default_config());

        // Interior deletion + substitution in 5' primer, interior insertion + lowercase in 3' primer
        let fwd_mut = b"acgtacgacgtacgtacgt"; // 1 interior deletion (19 bp -> 1 edit / 20 = 5%)
        let rev_rc_mut = b"tgcattgcatgcatgcatgca"; // 1 interior insertion + lowercase
        let amplicon = b"cccccccccccccccccccccccccccccc";

        let mut read = Vec::new();
        read.extend_from_slice(b"ggg");
        read.extend_from_slice(fwd_mut);
        read.extend_from_slice(amplicon);
        read.extend_from_slice(rev_rc_mut);
        read.extend_from_slice(b"ttt");

        let region = matcher.search_primers(&read).expect("indel match");
        assert!(!region.reverse_complement);
        assert_eq!(&read[region.start..region.end], amplicon);
    }

    #[test]
    fn truncated_primers_at_true_ends_match_down_to_min_overlap() {
        let fwd = "ACGTACGTTAGCTAGCATGC"; // 20 bp
        let rev = "GCTAGCTAGGATCCGAATTC"; // 20 bp
        let primers = PrimerSet::new(fwd, rev).unwrap();
        let rev_rc = primers.reverse_rc.clone();
        let mut matcher = PrimerMatcher::new(primers, default_config());

        let amplicon = b"TTTTTGGGGGCCCCCAAAAATTTTTGGGGGCCCCCAAAAA";

        // 5' primer truncated to last 8 bases; 3' primer truncated to first 7 bases
        let mut read = Vec::new();
        read.extend_from_slice(&fwd.as_bytes()[12..]); // 8 bp suffix at pos 0
        read.extend_from_slice(amplicon);
        read.extend_from_slice(&rev_rc[..7]); // 7 bp prefix at read end

        let region = matcher
            .search_primers(&read)
            .expect("truncated primers >= -O 6 should match");
        assert!(!region.reverse_complement);
        assert_eq!(&read[region.start..region.end], amplicon);

        // Truncated below min_overlap (only 5 bp on 5' end) must NOT match
        let mut too_short = Vec::new();
        too_short.extend_from_slice(&fwd.as_bytes()[15..]); // 5 bp < 6
        too_short.extend_from_slice(amplicon);
        too_short.extend_from_slice(&rev_rc[..7]);
        assert!(matcher.search_primers(&too_short).is_none());
    }

    #[test]
    fn interior_window_cutoff_overhang_is_rejected() {
        let fwd = "ACGTACGTTAGCTAGCATGC"; // 20 bp
        let rev = "GCTAGCTAGGATCCGAATTC"; // 20 bp
        let primers = PrimerSet::new(fwd, rev).unwrap();
        let rev_rc = primers.reverse_rc.clone();
        let mut matcher = PrimerMatcher::new(
            primers,
            SearchConfig {
                error_rate: 0.15,
                window: 30,
                min_overlap: 6,
                max_n_frac: DEFAULT_MAX_N_FRAC,
            },
        );

        // Place only an 8-bp prefix of `fwd` right at the interior window boundary (pos 22..30),
        // followed by completely unrelated bases — NOT a true read-end truncation!
        let mut read = vec![b'C'; 22];
        read.extend_from_slice(&fwd.as_bytes()[..8]);
        read.extend_from_slice(&[b'T'; 40]);
        read.extend_from_slice(&rev_rc);

        assert!(
            matcher.search_primers(&read).is_none(),
            "spurious overhang across interior window boundary must be rejected"
        );
    }

    #[test]
    fn poly_n_tracts_do_not_produce_false_primer_matches() {
        let primers = PrimerSet::new(FWD_27F, REV_1492R).unwrap();
        let mut matcher = PrimerMatcher::new(primers, default_config());

        let read = vec![b'N'; 200];
        assert!(
            matcher.search_primers(&read).is_none(),
            "poly-N read must be rejected by max_n_frac"
        );
    }

    #[test]
    fn short_read_inverted_scenario1_falls_through_to_scenario2() {
        let fwd = "AAAACCCCGGGGTTTT"; // 16 bp
        let rev = "CTCTCTCTAGAGAGAG"; // 16 bp
        let primers = PrimerSet::new(fwd, rev).unwrap();
        let fwd_rc = primers.forward_rc.clone();
        let mut matcher = PrimerMatcher::new(
            primers,
            SearchConfig {
                error_rate: 0.0,
                window: 100,
                min_overlap: 16,
                max_n_frac: DEFAULT_MAX_N_FRAC,
            },
        );

        // Build a short Scenario 2 read where `rev` is at start and `fwd_rc` is at end.
        // Note: `fwd` is palindromic (`rc(AAAACCCCGGGGTTTT) == AAAACCCCGGGGTTTT`) and `rev`
        // is also palindromic (`rc(CTCTCTCTAGAGAGAG) == CTCTCTCTAGAGAGAG`)!
        // Because window=100 covers the whole read, Scenario 1 sees `fwd` at the END and `rev_rc`
        // at the START (`five.end >= three.start` -> invalid), and must fall through to Scenario 2!
        let amplicon = b"ATGATGATG";
        let mut read = Vec::new();
        read.extend_from_slice(rev.as_bytes());
        read.extend_from_slice(amplicon);
        read.extend_from_slice(&fwd_rc);

        let region = matcher
            .search_primers(&read)
            .expect("must fall through inverted Scenario 1 to Scenario 2");
        assert!(region.reverse_complement);
        assert_eq!(&read[region.start..region.end], amplicon);
    }

    #[test]
    fn noisy_spurious_forward_match_yields_to_clean_reverse_strand_match() {
        let fwd = "AGAGTTTGATCCTGGCTCAG"; // 20 bp
        let rev = "ACCGCCCCAGTCAAACT"; // 17 bp (2241R)
        let primers = PrimerSet::new(fwd, rev).unwrap();
        let fwd_rc = primers.forward_rc.clone();
        let mut matcher = PrimerMatcher::new(
            primers,
            SearchConfig {
                error_rate: 0.25,
                window: 100,
                min_overlap: 6,
                max_n_frac: DEFAULT_MAX_N_FRAC,
            },
        );

        // Build a reverse-strand read (`rev` at 5', `fwd_rc` at 3', 0 edits) whose terminal 100 bp
        // windows ALSO contain noisy 4-edit decoys of `fwd` (4/20 = 0.20) and `rev_rc` (4/17 = 0.235).
        let mut insert_on_rev_strand = Vec::new();
        insert_on_rev_strand.extend_from_slice(b"TTTTTTTGATCCTGGCTCAG"); // 4-edit decoy of fwd
        insert_on_rev_strand.extend_from_slice(&b"GGGGCCCC".repeat(30)); // 240 bp spacer
        insert_on_rev_strand.extend_from_slice(b"TTTTTGACTGGGGCGGT"); // 4-edit decoy of rev_rc

        let mut read = Vec::new();
        read.extend_from_slice(rev.as_bytes());
        read.extend_from_slice(&insert_on_rev_strand);
        read.extend_from_slice(&fwd_rc);

        let region = matcher.search_primers(&read).expect("reverse-strand match");
        assert!(region.reverse_complement);
        assert_eq!(&read[region.start..region.end], &insert_on_rev_strand[..]);
    }

    #[test]
    fn empty_and_tiny_reads_return_none() {
        let primers = PrimerSet::new(FWD_27F, REV_1492R).unwrap();
        let mut matcher = PrimerMatcher::new(primers, default_config());
        assert!(matcher.search_primers(b"").is_none());
        assert!(matcher.search_primers(b"ACGT").is_none());
    }
}
