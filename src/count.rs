/// Step 1 – count reads per fixed-size genomic bin.
///
/// Rules:
///   • Uses the read *start* position (leftmost mapped base) to assign a bin.
///   • Only primary, mapped reads are counted:
///       not unmapped (0x4), not secondary (0x100), not supplementary (0x800),
///       not QC-fail (0x200), not duplicate (0x400).
///   • Reads with `record.mapq() < min_mapq` are skipped. The threshold is
///     supplied by the caller (CLI `--min-mapq`, default `0` = no filter).
///     Set `min_mapq = 40` to mirror the original Wenjing/OLINE pipeline filter
///     (sambamba -F "mapping_quality>=40"), keeping only confidently
///     unique-mapped reads.
///   • Works with any sorted BAM — no index required.
///
/// Post-count filters (call in order after count_reads):
///   C2  apply_blacklist  — zero out ENCODE-blacklisted bins
///   C3  filter_low_coverage — zero out bins below a depth fraction of the median
use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::BTreeMap;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::io::BinCount;

/// Skip flags: unmapped | secondary | supplementary | QC-fail | duplicate
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x800 | 0x200 | 0x400;

/// Is this a chromosome the report plots, as opposed to a scaffold/decoy/alt?
///
/// References carry anywhere from 66 contigs (our mm10) to several thousand with
/// decoys, and only the canonical set is ever drawn — so only that set is worth
/// recording.
pub fn is_canonical_chrom(name: &str) -> bool {
    let body = name.strip_prefix("chr").unwrap_or(name);
    body.chars().all(|c| c.is_ascii_digit()) && !body.is_empty()
        || matches!(body, "X" | "Y" | "M" | "MT")
}

/// Chromosome lengths from the BAM header — the lengths the bin scaffold below is
/// built from, and therefore the coordinate space the profile lives in.
///
/// Recorded in run_summary.json so the report never has to infer sizes from an
/// assembly *name*. A name is not enough: hg19 and hg38 are both "human" but differ
/// by up to 2.8 Mb on chr9, and reading one as the other silently misplaces every
/// coordinate. Returns the canonical chromosomes plus a count of everything else.
pub fn chrom_lengths_from_bam(bam_path: &str) -> Result<(BTreeMap<String, u64>, usize)> {
    let reader = bam::Reader::from_path(bam_path)
        .with_context(|| format!("opening {bam_path} to read its header"))?;
    let header = reader.header();
    let mut out = BTreeMap::new();
    let mut others = 0usize;
    for tid in 0..header.target_count() {
        let name = String::from_utf8_lossy(header.tid2name(tid)).to_string();
        let len = header.target_len(tid).unwrap_or(0);
        if len == 0 {
            continue;
        }
        if is_canonical_chrom(&name) {
            out.insert(name, len);
        } else {
            others += 1;
        }
    }
    Ok((out, others))
}

pub fn count_reads(bam_path: &str, bin_size: u64, min_mapq: u8) -> Result<Vec<BinCount>> {
    anyhow::ensure!(bin_size > 0, "bin_size must be > 0");

    let mut reader = bam::Reader::from_path(bam_path)?;

    // Build bin scaffold from BAM header
    let header_view = reader.header().clone();
    let mut bin_meta: Vec<BinCount> = Vec::new();
    let mut index_map: HashMap<(u32, u64), usize> = HashMap::new();

    for tid in 0..header_view.target_count() {
        let chrom = String::from_utf8_lossy(header_view.tid2name(tid)).to_string();
        let chrom_len = header_view.target_len(tid).unwrap_or(0);
        let mut start = 0u64;
        while start < chrom_len {
            let end = (start + bin_size).min(chrom_len);
            let idx = bin_meta.len();
            bin_meta.push(BinCount {
                chrom: chrom.clone(),
                start,
                end,
                count: 0,
                gc: 0.0,
            });
            index_map.insert((tid, start), idx);
            start += bin_size;
        }
    }

    // Count reads
    let mut record = bam::Record::new();
    while let Some(result) = reader.read(&mut record) {
        result?;

        if record.flags() & SKIP_FLAGS != 0 {
            continue;
        }
        if record.mapq() < min_mapq {
            continue;
        }

        let tid = record.tid();
        if tid < 0 {
            continue;
        }
        let pos = record.pos() as u64;
        let bin_start = (pos / bin_size) * bin_size;

        if let Some(&idx) = index_map.get(&(tid as u32, bin_start)) {
            bin_meta[idx].count += 1;
        }
    }

    Ok(bin_meta)
}

/// C2: zero out bins that overlap an ENCODE-style blacklist BED file.
/// Any bin with ANY overlap with a blacklisted region has its count set to 0.
/// Must be called after count_reads(), before GC correction.
pub fn apply_blacklist(bins: &mut Vec<BinCount>, blacklist_path: &str) -> Result<()> {
    let file = File::open(blacklist_path)
        .with_context(|| format!("Cannot open blacklist BED: {}", blacklist_path))?;
    let reader = BufReader::new(file);

    // Build per-chrom sorted interval list
    let mut intervals: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.splitn(4, '\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let chrom = cols[0].to_string();
        let start: u64 = cols[1]
            .parse()
            .with_context(|| format!("Bad BED start: {line}"))?;
        let end: u64 = cols[2]
            .parse()
            .with_context(|| format!("Bad BED end: {line}"))?;
        intervals.entry(chrom).or_default().push((start, end));
    }
    for v in intervals.values_mut() {
        v.sort_unstable();
    }

    let mut n_masked = 0usize;
    for bin in bins.iter_mut() {
        if let Some(ivs) = intervals.get(&bin.chrom) {
            // All intervals with start < bin.end are candidates for overlap;
            // among those, overlap exists if any has end > bin.start.
            let upper = ivs.partition_point(|(rs, _)| *rs < bin.end);
            if ivs[..upper].iter().any(|(_, re)| *re > bin.start) {
                bin.count = 0;
                n_masked += 1;
            }
        }
    }
    eprintln!(
        "      C2 blacklist: {} / {} bins masked",
        n_masked,
        bins.len()
    );
    Ok(())
}

/// A3: build a boolean peak mask from a BED file. Returns a Vec<bool> aligned
/// to `bins` where `true` = bin overlaps at least one peak interval.
/// Unlike C2 (which zeros counts), A3 keeps bin counts intact — the mask is
/// passed to GC correction to exclude peak bins from the regression fit while
/// still applying the learned model to them.
pub fn build_peak_mask(bins: &[BinCount], peaks_path: &str) -> Result<Vec<bool>> {
    let file =
        File::open(peaks_path).with_context(|| format!("Cannot open peaks BED: {}", peaks_path))?;
    let reader = BufReader::new(file);

    let mut intervals: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
    for line in reader.lines() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.splitn(4, '\t').collect();
        if cols.len() < 3 {
            continue;
        }
        let chrom = cols[0].to_string();
        let start: u64 = cols[1]
            .parse()
            .with_context(|| format!("Bad BED start: {line}"))?;
        let end: u64 = cols[2]
            .parse()
            .with_context(|| format!("Bad BED end: {line}"))?;
        intervals.entry(chrom).or_default().push((start, end));
    }
    for v in intervals.values_mut() {
        v.sort_unstable();
    }

    let mut mask = vec![false; bins.len()];
    let mut n_peak = 0usize;
    for (i, bin) in bins.iter().enumerate() {
        if let Some(ivs) = intervals.get(&bin.chrom) {
            let upper = ivs.partition_point(|(rs, _)| *rs < bin.end);
            if ivs[..upper].iter().any(|(_, re)| *re > bin.start) {
                mask[i] = true;
                n_peak += 1;
            }
        }
    }
    eprintln!(
        "      A3 peaks: {} / {} bins overlap peaks (excluded from GC fit)",
        n_peak,
        bins.len()
    );
    Ok(mask)
}

/// C3: zero out bins whose read depth is below `min_fraction` of the genome-wide
/// median depth (computed over all non-zero bins). This removes centromeric,
/// satellite-repeat, and other low-mappability bins that distort GC correction.
/// Must be called after count_reads() and after C2 apply_blacklist().
/// `min_fraction = 0.2` is the recommended default (removes ~6.5% of mm10 bins
/// at WGS depth, validated empirically on OLINEU P0 2026-05-30).
/// Pass `min_fraction = 0.0` to disable.
pub fn filter_low_coverage(bins: &mut Vec<BinCount>, min_fraction: f64) {
    if min_fraction <= 0.0 {
        return;
    }
    let mut counts: Vec<u64> = bins.iter().map(|b| b.count).filter(|&c| c > 0).collect();
    if counts.is_empty() {
        return;
    }
    counts.sort_unstable();
    let median = counts[counts.len() / 2] as f64;
    let threshold = (min_fraction * median).floor() as u64;

    let mut n_filtered = 0usize;
    for bin in bins.iter_mut() {
        if bin.count < threshold {
            bin.count = 0;
            n_filtered += 1;
        }
    }
    eprintln!(
        "      C3 low-cov filter: median={:.0} reads, threshold={} ({:.0}% of median), {} / {} bins zeroed",
        median, threshold, min_fraction * 100.0, n_filtered, bins.len()
    );
}

#[cfg(test)]
mod tests {
    #[test]
    fn canonical_chroms_are_told_from_scaffolds() {
        for good in ["chr1", "chr22", "chrX", "chrY", "chrM", "1", "X", "MT"] {
            assert!(
                super::is_canonical_chrom(good),
                "{good} should be canonical"
            );
        }
        for bad in [
            "chrGL456210.1",
            "GL000009.2",
            "chr1_KI270706v1_random",
            "chrUn_GL000195v1",
            "chrEBV",
            "HLA-A*01:01:01:01",
            "",
        ] {
            assert!(
                !super::is_canonical_chrom(bad),
                "{bad} should not be canonical"
            );
        }
    }
}
