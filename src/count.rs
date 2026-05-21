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
use anyhow::Result;
use rust_htslib::bam::{self, Read};
use std::collections::HashMap;

use crate::io::BinCount;

/// Skip flags: unmapped | secondary | supplementary | QC-fail | duplicate
const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x800 | 0x200 | 0x400;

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
