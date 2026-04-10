use anyhow::Result;
use csv::{ReaderBuilder, WriterBuilder};
use serde::{Deserialize, Serialize};

// ── shared data types ──────────────────────────────────────────────────────

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BinCount {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub count: u64,
    pub gc: f64, // filled in by gc_correct, 0.0 before that step
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CorrectedBin {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Segment {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
    pub num_bins: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CnCall {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
    pub cn_state: i32,
}

// ── writers ───────────────────────────────────────────────────────────────

pub fn write_bin_counts(path: &str, bins: &[BinCount]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for b in bins {
        wtr.serialize(b)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_corrected(path: &str, bins: &[CorrectedBin]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for b in bins {
        wtr.serialize(b)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_segments(path: &str, segs: &[Segment]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for s in segs {
        wtr.serialize(s)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_cn_calls(path: &str, calls: &[CnCall]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for c in calls {
        wtr.serialize(c)?;
    }
    wtr.flush()?;
    Ok(())
}

// ── readers ───────────────────────────────────────────────────────────────

pub fn read_bin_counts(path: &str) -> Result<Vec<BinCount>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_corrected(path: &str) -> Result<Vec<CorrectedBin>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_cn_calls(path: &str) -> Result<Vec<CnCall>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_segments(path: &str) -> Result<Vec<Segment>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use std::path::PathBuf;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn tmp_path(name: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("cnunify_{name}_{nanos}.tsv"))
    }

    #[test]
    fn round_trip_all_tsv_types() {
        let counts = vec![BinCount {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            count: 10,
            gc: 0.42,
        }];
        let corrected = vec![CorrectedBin {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
        }];
        let segments = vec![Segment {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
            num_bins: 1,
        }];
        let calls = vec![CnCall {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
            cn_state: 2,
        }];

        let counts_path = tmp_path("counts");
        let corrected_path = tmp_path("corrected");
        let segments_path = tmp_path("segments");
        let calls_path = tmp_path("calls");

        write_bin_counts(counts_path.to_str().unwrap(), &counts).unwrap();
        write_corrected(corrected_path.to_str().unwrap(), &corrected).unwrap();
        write_segments(segments_path.to_str().unwrap(), &segments).unwrap();
        write_cn_calls(calls_path.to_str().unwrap(), &calls).unwrap();

        assert_eq!(
            read_bin_counts(counts_path.to_str().unwrap()).unwrap()[0].count,
            10
        );
        assert_eq!(
            read_corrected(corrected_path.to_str().unwrap()).unwrap()[0].log2_ratio,
            0.25
        );
        assert_eq!(
            read_segments(segments_path.to_str().unwrap()).unwrap()[0].num_bins,
            1
        );
        assert_eq!(
            read_cn_calls(calls_path.to_str().unwrap()).unwrap()[0].cn_state,
            2
        );

        let _ = fs::remove_file(counts_path);
        let _ = fs::remove_file(corrected_path);
        let _ = fs::remove_file(segments_path);
        let _ = fs::remove_file(calls_path);
    }
}
