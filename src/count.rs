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
use crate::io::BinStatus;
use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use std::collections::BTreeMap;
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

use crate::io::BinCount;

/// Skip flags: unmapped | secondary | supplementary | QC-fail | duplicate
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x800 | 0x200 | 0x400;

/// Sequence-name filtering deliberately does **not** happen here.
///
/// It used to: only `chr`+digits, X, Y, M were recorded. That dropped every
/// chromosome of wheat (1A..7D), barley (1H..7H) and yeast (I..XVI), five of six in
/// C. elegans, four in Drosophila (2L/2R/3L/3R) and Z/W in birds — and on Ensembl
/// references, where scaffolds are named with bare digits, it *admitted* 1817 of
/// 1870 fly sequences. See notes/ISSUE-chromosome-naming.md.
///
/// Recording everything keeps run_summary.json a faithful description of the
/// profile's coordinate space, and leaves "what counts as a chromosome" entirely to
/// the report, where it can be fixed without re-running anything. Measured cost:
/// 1.6 kB of JSON for mm10, ~12 kB for hg38, 66 kB for the worst reference surveyed
/// (bosTau9, 2211 contigs).
const MAX_RECORDED_CONTIGS: usize = 5000;

/// Chromosome lengths from the BAM header — the lengths the bin scaffold below is
/// built from, and therefore the coordinate space the profile lives in.
///
/// Recorded in run_summary.json so the report never has to infer sizes from an
/// assembly *name*. A name is not enough: hg19 and hg38 are both "human" but differ
/// by up to 2.8 Mb on chr9, and reading one as the other silently misplaces every
/// coordinate. Returns the lengths plus a count of any contigs beyond the cap.
pub fn chrom_lengths_from_bam(bam_path: &str) -> Result<(BTreeMap<String, u64>, usize)> {
    let reader = bam::Reader::from_path(bam_path)
        .with_context(|| format!("opening {bam_path} to read its header"))?;
    let header = reader.header();
    let mut all: Vec<(String, u64)> = Vec::new();
    for tid in 0..header.target_count() {
        let name = String::from_utf8_lossy(header.tid2name(tid)).to_string();
        let len = header.target_len(tid).unwrap_or(0);
        if len > 0 {
            all.push((name, len));
        }
    }
    Ok(cap_contigs(all))
}

/// Keep the longest `MAX_RECORDED_CONTIGS`, and report how many were left out.
/// A reference with tens of thousands of contigs should not bloat every summary,
/// and the ones that matter for a genome plot are always among the longest.
pub(crate) fn cap_contigs(mut all: Vec<(String, u64)>) -> (BTreeMap<String, u64>, usize) {
    if all.len() <= MAX_RECORDED_CONTIGS {
        let n = all.len();
        let _ = n;
        return (all.into_iter().collect(), 0);
    }
    all.sort_by(|a, b| b.1.cmp(&a.1));
    let dropped = all.len() - MAX_RECORDED_CONTIGS;
    all.truncate(MAX_RECORDED_CONTIGS);
    (all.into_iter().collect(), dropped)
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
                status: BinStatus::Ok,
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
/// Mask at count time. Delegates to the shared loader in `mask.rs` so the two
/// application points cannot drift apart.
/// Returns the mask, so the caller can record which panel produced the profile.
pub fn apply_blacklist(
    bins: &mut [BinCount],
    blacklist_path: &str,
) -> Result<crate::mask::BedMask> {
    let m = crate::mask::BedMask::load(blacklist_path)?;
    m.check_fits(bins)?;
    let n = m.apply_to_counts(bins);
    eprintln!(
        "      blacklist {} ({}): {} intervals, {:.1} Mb -> {} / {} bins masked",
        m.name,
        &m.md5[..8],
        m.n_intervals,
        m.total_bp as f64 / 1e6,
        n,
        bins.len()
    );
    Ok(m)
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
            // Record *why*, or this bin is indistinguishable from an assembly gap.
            // It is not the same thing: it had reads, just too few to trust. Only
            // overwrite Ok — a blacklisted bin stays masked, since declaring a region
            // not-evidence is the more specific statement.
            //
            // `count > 0` is the load-bearing part, and must be tested before the
            // zeroing below: a bin with no reads is also below any threshold, so
            // without it every assembly gap would be labelled `lowdepth` whenever
            // this filter runs. `lowdepth` is absorbed and `nocov` cuts, so that
            // would quietly disable gap cutting on exactly the runs it is meant for.
            if bin.status == BinStatus::Ok && bin.count > 0 {
                bin.status = BinStatus::Lowdepth;
            }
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
    /// Nothing is filtered by name at record time — that is the report's job now.
    ///
    /// The old rule here (`chr` + digits, or X/Y/M) dropped every chromosome of
    /// wheat, barley and yeast, and on Ensembl references admitted 1817 of 1870
    /// Drosophila scaffolds because they are named with bare digits.
    #[test]
    fn every_contig_is_recorded_and_only_the_cap_drops_any() {
        let refr: Vec<(String, u64)> = vec![
            ("chr1".into(), 248_956_422),
            ("chr2L".into(), 23_513_712),
            ("I".into(), 230_218),
            ("1H".into(), 558_535_432),
            ("chrUn_GL000195v1".into(), 182_896),
            ("HLA-A*01:01:01:01".into(), 3_503),
        ];
        let (kept, dropped) = super::cap_contigs(refr.clone());
        assert_eq!(kept.len(), refr.len(), "every contig must be recorded");
        assert_eq!(dropped, 0);
        assert_eq!(kept["chr2L"], 23_513_712);
        assert_eq!(kept["I"], 230_218);
        assert_eq!(kept["1H"], 558_535_432);
    }

    /// Beyond the cap the longest survive, so a genome plot is never the casualty.
    #[test]
    fn contig_cap_keeps_the_longest_and_counts_the_rest() {
        let many: Vec<(String, u64)> = (0..super::MAX_RECORDED_CONTIGS + 10)
            .map(|i| (format!("c{i}"), i as u64 + 1))
            .collect();
        let (kept, dropped) = super::cap_contigs(many);
        assert_eq!(kept.len(), super::MAX_RECORDED_CONTIGS);
        assert_eq!(dropped, 10);
        assert!(
            kept.contains_key(&format!("c{}", super::MAX_RECORDED_CONTIGS + 9)),
            "the longest contigs must be the ones kept"
        );
    }
}

#[cfg(test)]
mod lowdepth_vs_nocov_tests {
    use super::*;

    /// A bin with zero reads must not be labelled `lowdepth`.
    ///
    /// `lowdepth` means "had reads, too few to trust" and is absorbed; `nocov` means
    /// "nothing here" and cuts the segment. An assembly gap has zero reads, so if the
    /// depth filter claims it, a centromere is labelled a depth artefact and the
    /// absorption fix never fires on it.
    #[test]
    fn a_zero_read_bin_is_not_called_lowdepth() {
        let mut bins: Vec<BinCount> = (0..10)
            .map(|i| BinCount {
                chrom: "chr1".into(),
                start: i * 50_000,
                end: (i + 1) * 50_000,
                count: if i < 5 { 100 } else { 0 },
                gc: 0.5,
                status: BinStatus::Ok,
            })
            .collect();
        filter_low_coverage(&mut bins, 0.2);
        let zero_bin = &bins[7];
        assert_eq!(
            zero_bin.status,
            BinStatus::Ok,
            "a zero-read bin must stay Ok here so gc_correct can label it Nocov; \
             got {:?}, which would be absorbed instead of cutting",
            zero_bin.status
        );
    }
}
