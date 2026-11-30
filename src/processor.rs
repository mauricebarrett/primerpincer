//! Parallel FASTQ record processor with inline filtering, zero-`unsafe` byte handling,
//! reusable per-worker scratch buffers, and batch-merged statistics.

use crate::compression::OutputWriter;
use crate::filter::FilterConfig;
use crate::primer::{PrimerMatcher, reverse_complement_into};
use paraseq::prelude::*;
use std::io::{self, Write};
use std::sync::{Arc, Mutex};

/// Aggregate QC counters across all processed reads.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Stats {
    pub input: usize,
    pub trimmed: usize,
    pub rc_oriented: usize,
    pub size_filtered: usize,
    pub quality_filtered: usize,
    pub written: usize,
}

impl Stats {
    fn merge(&mut self, other: &Stats) {
        self.input += other.input;
        self.trimmed += other.trimmed;
        self.rc_oriented += other.rc_oriented;
        self.size_filtered += other.size_filtered;
        self.quality_filtered += other.quality_filtered;
        self.written += other.written;
    }

    pub fn post_size(&self) -> usize {
        self.trimmed.saturating_sub(self.size_filtered)
    }

    pub fn post_quality(&self) -> usize {
        self.post_size().saturating_sub(self.quality_filtered)
    }
}

/// Shared output writer and merged stats protected by a single batch-level mutex.
pub struct SharedOutput {
    pub writer: OutputWriter,
    pub stats: Stats,
}

impl SharedOutput {
    pub fn new(writer: OutputWriter) -> Self {
        Self {
            writer,
            stats: Stats::default(),
        }
    }
}

/// Per-worker FASTQ amplicon processor implementing `paraseq::ParallelProcessor`.
pub struct AmpliconProcessor {
    matcher: PrimerMatcher,
    filter: FilterConfig,
    shared: Arc<Mutex<SharedOutput>>,
    local_buf: Vec<u8>,
    rc_seq: Vec<u8>,
    rc_qual: Vec<u8>,
    local_stats: Stats,
}

impl AmpliconProcessor {
    pub fn new(
        matcher: PrimerMatcher,
        filter: FilterConfig,
        shared: Arc<Mutex<SharedOutput>>,
    ) -> Self {
        Self {
            matcher,
            filter,
            shared,
            local_buf: Vec::with_capacity(256 * 1024),
            rc_seq: Vec::new(),
            rc_qual: Vec::new(),
            local_stats: Stats::default(),
        }
    }
}

#[inline]
fn append_fastq_record(buf: &mut Vec<u8>, id: &[u8], seq: &[u8], qual: &[u8]) {
    buf.reserve(id.len() + seq.len() + qual.len() + 6);
    buf.push(b'@');
    buf.extend_from_slice(id);
    buf.push(b'\n');
    buf.extend_from_slice(seq);
    buf.extend_from_slice(b"\n+\n");
    buf.extend_from_slice(qual);
    buf.push(b'\n');
}

impl Clone for AmpliconProcessor {
    /// Each cloned worker starts with fresh empty local buffers and zeroed counters,
    /// preventing accidental duplicate writes or double-counted stats.
    fn clone(&self) -> Self {
        Self {
            matcher: self.matcher.clone(),
            filter: self.filter,
            shared: Arc::clone(&self.shared),
            local_buf: Vec::with_capacity(256 * 1024),
            rc_seq: Vec::new(),
            rc_qual: Vec::new(),
            local_stats: Stats::default(),
        }
    }
}

impl<R: Record> ParallelProcessor<R> for AmpliconProcessor {
    fn process_record(&mut self, record: R) -> paraseq::Result<()> {
        self.local_stats.input += 1;

        let seq = record.seq();
        let qual = record.qual().ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "Missing FASTQ quality scores")
        })?;
        if seq.len() != qual.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "FASTQ sequence length ({}) does not match quality length ({})",
                    seq.len(),
                    qual.len()
                ),
            )
            .into());
        }

        let Some(region) = self.matcher.search_primers(&seq) else {
            return Ok(());
        };
        if region.end <= region.start || region.end > seq.len() {
            return Ok(());
        }

        self.local_stats.trimmed += 1;
        let trimmed_len = region.end - region.start;

        if !self.filter.passes_size(trimmed_len) {
            self.local_stats.size_filtered += 1;
            return Ok(());
        }

        let trimmed_seq = &seq[region.start..region.end];
        let trimmed_qual = &qual[region.start..region.end];

        // Mean error probability is invariant to reversing quality order,
        // so filter before doing any RC work!
        if !self.filter.passes_quality(trimmed_qual) {
            self.local_stats.quality_filtered += 1;
            return Ok(());
        }

        let id = record.id();
        if region.reverse_complement {
            self.local_stats.rc_oriented += 1;
            reverse_complement_into(trimmed_seq, &mut self.rc_seq);
            self.rc_qual.clear();
            self.rc_qual.reserve(trimmed_qual.len());
            self.rc_qual.extend(trimmed_qual.iter().rev().copied());
            append_fastq_record(&mut self.local_buf, id, &self.rc_seq, &self.rc_qual);
        } else {
            append_fastq_record(&mut self.local_buf, id, trimmed_seq, trimmed_qual);
        }

        self.local_stats.written += 1;
        Ok(())
    }

    fn on_batch_complete(&mut self) -> paraseq::Result<()> {
        if self.local_buf.is_empty() && self.local_stats.input == 0 {
            return Ok(());
        }

        let mut shared = self.shared.lock().map_err(|_| {
            io::Error::other("Output writer lock was poisoned by a panicked worker thread")
        })?;
        if !self.local_buf.is_empty() {
            shared.writer.write_all(&self.local_buf)?;
            self.local_buf.clear();
        }
        shared.stats.merge(&self.local_stats);
        self.local_stats = Stats::default();
        Ok(())
    }
}
