//! Regions that are not evidence.
//!
//! One BED loader, used by both places a mask can be applied: `count` (before the GC
//! fit, so the model and the median are fitted without the artefact bins) and
//! `segment` (so an existing result can be re-masked from its retained
//! `cn_bins.tsv`, with no BAM). Both produce the same `BinStatus::Masked`, so the
//! two paths are indistinguishable downstream.
//!
//! Deliberately one implementation. The genome logic in this codebase was written
//! twice once before, in `report.rs` and `generate_report.py`, and every fix had to
//! be made twice — three of them were made once and shipped as a bug on the other
//! side.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use anyhow::{Context, Result};
use md5::{Digest, Md5};

use crate::io::{BinCount, BinStatus, CorrectedBin};

/// A BED mask: sorted, merged intervals per chromosome, plus its provenance.
#[derive(Debug)]
pub struct BedMask {
    intervals: BTreeMap<String, Vec<(u64, u64)>>,
    /// File name as given, for the report header and run_summary.json.
    pub name: String,
    /// MD5 of the file bytes, so a run can always be tied to the mask it used.
    /// Reproducible with `md5sum` — the point is that a reader can check it.
    pub md5: String,
    pub n_intervals: usize,
    pub total_bp: u64,
}

impl BedMask {
    pub fn load(path: &str) -> Result<Self> {
        let bytes = fs::read(path).with_context(|| format!("cannot open blacklist BED: {path}"))?;
        let md5 = format!("{:x}", Md5::digest(&bytes));
        let text = String::from_utf8_lossy(&bytes);

        let mut raw: BTreeMap<String, Vec<(u64, u64)>> = BTreeMap::new();
        for (lineno, line) in text.lines().enumerate() {
            let line = line.trim();
            // BED allows track/browser lines and comments; skip them rather than
            // failing, since UCSC downloads carry them.
            if line.is_empty()
                || line.starts_with('#')
                || line.starts_with("track")
                || line.starts_with("browser")
            {
                continue;
            }
            let cols: Vec<&str> = line.split('\t').collect();
            anyhow::ensure!(
                cols.len() >= 3,
                "{path}:{}: BED needs at least 3 tab-separated columns, got {}",
                lineno + 1,
                cols.len()
            );
            let start: u64 = cols[1]
                .trim()
                .parse()
                .with_context(|| format!("{path}:{}: bad BED start", lineno + 1))?;
            let end: u64 = cols[2]
                .trim()
                .parse()
                .with_context(|| format!("{path}:{}: bad BED end", lineno + 1))?;
            anyhow::ensure!(
                end > start,
                "{path}:{}: BED end must be > start ({start} >= {end})",
                lineno + 1
            );
            raw.entry(cols[0].to_string())
                .or_default()
                .push((start, end));
        }

        // Sort and merge. The overlap test below relies on sorted starts, and the
        // panels we ship are not coordinate-sorted as delivered.
        let mut intervals = BTreeMap::new();
        let mut n_intervals = 0usize;
        let mut total_bp = 0u64;
        for (chrom, mut ivs) in raw {
            ivs.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(ivs.len());
            for (s, e) in ivs {
                match merged.last_mut() {
                    Some(last) if s <= last.1 => last.1 = last.1.max(e),
                    _ => merged.push((s, e)),
                }
            }
            n_intervals += merged.len();
            total_bp += merged.iter().map(|(s, e)| e - s).sum::<u64>();
            intervals.insert(chrom, merged);
        }

        let name = Path::new(path)
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| path.to_string());

        Ok(Self {
            intervals,
            name,
            md5,
            n_intervals,
            total_bp,
        })
    }

    /// Does `[start, end)` touch any masked interval on `chrom`?
    pub fn overlaps(&self, chrom: &str, start: u64, end: u64) -> bool {
        let Some(ivs) = self.intervals.get(chrom) else {
            return false;
        };
        // Intervals are merged and sorted, so every candidate has start < end;
        // among those, an overlap exists iff one has its end > start.
        let upper = ivs.partition_point(|(is, _)| *is < end);
        ivs[..upper].iter().any(|(_, ie)| *ie > start)
    }

    /// Mask at count time: zero the count *and* record why.
    ///
    /// Zeroing is what excludes the bin from the GC fit and the median (both filter
    /// `count > 0`); the status is what keeps it distinguishable from a bin that
    /// genuinely had no reads. Before v0.7.3 only the zeroing happened, so the two
    /// were identical in every output.
    pub fn apply_to_counts(&self, bins: &mut [BinCount]) -> usize {
        let mut n = 0;
        for b in bins.iter_mut() {
            if self.overlaps(&b.chrom, b.start, b.end) {
                b.count = 0;
                b.status = BinStatus::Masked;
                n += 1;
            }
        }
        n
    }

    /// Mask at segment time, on already-corrected bins.
    ///
    /// The log2 is set to the sentinel so that any reader applying the usual
    /// `log2 > -3.5` test excludes it, exactly as it would a no-coverage bin.
    pub fn apply_to_bins(&self, bins: &mut [CorrectedBin]) -> usize {
        let mut n = 0;
        for b in bins.iter_mut() {
            if self.overlaps(&b.chrom, b.start, b.end) {
                b.log2_ratio = -5.0;
                b.status = BinStatus::Masked;
                n += 1;
            }
        }
        n
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn bed(body: &str) -> tempfile::NamedTempFile {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        write!(f, "{body}").unwrap();
        f.flush().unwrap();
        f
    }

    #[test]
    fn unsorted_and_overlapping_intervals_are_sorted_and_merged() {
        // As delivered, our empirical panel is not coordinate-sorted, and the
        // overlap test needs sorted starts.
        let f = bed("chr1\t500\t600\nchr1\t100\t200\nchr1\t150\t250\nchr2\t0\t10\n");
        let m = BedMask::load(f.path().to_str().unwrap()).unwrap();
        assert_eq!(m.n_intervals, 3, "100-200 and 150-250 must merge");
        assert_eq!(m.total_bp, 150 + 100 + 10);
        assert!(m.overlaps("chr1", 240, 260));
        assert!(!m.overlaps("chr1", 260, 400));
        assert!(
            !m.overlaps("chr3", 0, 1000),
            "absent chromosome is unmasked"
        );
    }

    #[test]
    fn half_open_boundaries_do_not_leak() {
        let f = bed("chr1\t100\t200\n");
        let m = BedMask::load(f.path().to_str().unwrap()).unwrap();
        assert!(
            !m.overlaps("chr1", 0, 100),
            "bin ending exactly at the start"
        );
        assert!(m.overlaps("chr1", 99, 101));
        assert!(m.overlaps("chr1", 199, 201));
        assert!(
            !m.overlaps("chr1", 200, 300),
            "bin starting exactly at the end"
        );
    }

    #[test]
    fn track_lines_and_comments_are_skipped_not_fatal() {
        // UCSC downloads carry these.
        let f = bed("track name=mask\n# built 2026-09-28\nchr1\t0\t100\n\n");
        let m = BedMask::load(f.path().to_str().unwrap()).unwrap();
        assert_eq!(m.n_intervals, 1);
    }

    #[test]
    fn malformed_bed_fails_loudly_with_the_line_number() {
        let f = bed("chr1\t100\t200\nchr1\tnope\t300\n");
        let e = BedMask::load(f.path().to_str().unwrap())
            .unwrap_err()
            .to_string();
        assert!(e.contains(":2:"), "should name the offending line: {e}");

        let f = bed("chr1\t300\t100\n");
        let e = BedMask::load(f.path().to_str().unwrap())
            .unwrap_err()
            .to_string();
        assert!(e.contains("end must be > start"), "{e}");
    }

    #[test]
    fn md5_matches_md5sum_of_the_file() {
        // The whole point of recording it is that a reader can verify it.
        let f = bed("chr1\t0\t100\n");
        let m = BedMask::load(f.path().to_str().unwrap()).unwrap();
        // md5("chr1\t0\t100\n")
        assert_eq!(m.md5.len(), 32);
        assert_eq!(m.md5, format!("{:x}", Md5::digest(b"chr1\t0\t100\n")));
    }
}
