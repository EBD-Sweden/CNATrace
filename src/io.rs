use std::fs::File;
use std::io::Write;
use std::path::Path;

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
    /// Why this bin was excluded, if it was. Set by `--blacklist` and
    /// `--min-bin-depth-fraction`, and carried through GC correction so the reason
    /// survives into cn_bins.tsv instead of collapsing to a bare -5 sentinel.
    #[serde(default)]
    pub status: BinStatus,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CorrectedBin {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
    /// Appended in v0.7.3, always last, and `default` so a pre-v0.7.3
    /// cn_bins.tsv (four columns) still deserialises — every bin in such a file
    /// is read as `ok`, which is what it meant.
    #[serde(default)]
    pub status: BinStatus,
}

/// Why a bin carries no usable evidence.
///
/// Before v0.7.3 every excluded bin was written as the bare `-5.0` sentinel, so a
/// blacklisted pericentromere and a genuine assembly gap were indistinguishable in
/// every output. They are excluded for different reasons and belong in different
/// coverage buckets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum BinStatus {
    /// Usable evidence.
    #[default]
    Ok,
    /// Overlaps a `--blacklist` interval: not evidence, by declaration.
    Masked,
    /// No reads: assembly gap, unmappable repeat, absent chromosome.
    Nocov,
    /// Zeroed by `--min-bin-depth-fraction`.
    Lowdepth,
}

impl BinStatus {
    /// Does this bin contribute evidence to the GC fit, the median and CBS?
    pub fn is_usable(self) -> bool {
        matches!(self, BinStatus::Ok)
    }
}

/// What a row of cn_profile.tsv represents.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum CallStatus {
    /// A CBS/HMM segment with a copy-number call.
    #[default]
    Called,
    /// A run of blacklisted bins, long enough to cut the segment.
    Masked,
    /// A run of no-coverage or low-depth bins, long enough to cut the segment.
    Nocov,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Segment {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
    pub num_bins: usize,
    /// `Called` for a real segment; `Masked`/`Nocov` for an excluded span that was
    /// long enough to cut the segmentation.
    #[serde(default)]
    pub status: CallStatus,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CnCall {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub log2_ratio: f64,
    pub cn_state: i32,
    /// Appended in v0.7.3, always last, `default` for older files.
    ///
    /// Masked and nocov rows carry `log2_ratio = -5.0` and `cn_state = -1`
    /// deliberately: every existing reader treats log2 < -3.5 as uncalled, so an
    /// old reader cannot mistake one for a homozygous deletion. `cn_state = -1`
    /// alone would be clamped to CN 0 by importers.
    #[serde(default)]
    pub status: CallStatus,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RunSummary {
    /// Build that produced this run. The rest of this file records what was
    /// *requested*; behaviour has changed between versions under identical
    /// arguments (assay-specific CBS in v0.6.5, `hmm` removed from --gc-method in
    /// v0.6.8), so the arguments alone do not identify what actually happened.
    #[serde(default, alias = "cnunify_version")]
    pub cnatrace_version: String,
    /// The literal argv of the invocation, shell-quoted. Reproducing a run from
    /// the parsed fields means re-deriving every default; this is the command to
    /// re-run. Older summaries predate the field and leave it empty.
    #[serde(default)]
    pub command_line: String,
    /// Chromosome lengths the run's coordinate space was built from (BAM header /
    /// cooler chroms), canonical chromosomes only. Authoritative for the report:
    /// an assembly *name* does not determine lengths (hg19 vs hg38 differ by up to
    /// 2.8 Mb on chr9), and this works for genomes no size table covers. Empty on
    /// summaries written before v0.7.1.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub chrom_lengths: std::collections::BTreeMap<String, u64>,
    /// How many contigs were left out of `chrom_lengths` because the reference had
    /// more than the cap. 0 for every normal reference — the largest surveyed
    /// (bosTau9, 2211 contigs) is well under it. Scaffolds are *not* filtered here;
    /// deciding what counts as a chromosome belongs to the report.
    #[serde(default)]
    pub n_other_contigs: usize,
    pub sample_id: String,
    pub input_type: String,
    pub input_path: String,
    pub fasta: String,
    pub assay: Option<String>,
    pub reference: Option<String>,
    pub bin_size: u64,
    #[serde(default)]
    pub min_mapq: u8,
    pub method: String,
    /// A1+A2: method actually applied. If A2's skip-weak-bias check fires,
    /// this is "none" while `method` retains the requested/auto-selected value.
    #[serde(default)]
    pub method_used: String,
    /// A2: measured GC–log(count) r² before correction. 0.0 when method=none.
    #[serde(default)]
    pub gc_bias_r2: f64,
    /// A2: true if correction was skipped because r² fell below threshold.
    #[serde(default)]
    pub gc_skipped_due_to_weak_bias: bool,
    pub output_profile: String,
    pub n_bins: usize,
    pub n_segments: usize,
    pub n_calls: usize,
    #[serde(default)]
    pub runtime_total_s: f64,
    #[serde(default)]
    pub stage_count_s: f64,
    #[serde(default)]
    pub stage_correct_s: f64,
    #[serde(default)]
    pub stage_segment_s: f64,
    #[serde(default)]
    pub stage_call_s: f64,
    #[serde(default)]
    pub cn_state_0: usize,
    #[serde(default)]
    pub cn_state_1: usize,
    #[serde(default)]
    pub cn_state_2: usize,
    #[serde(default)]
    pub cn_state_3: usize,
    #[serde(default)]
    pub cn_state_4: usize,
    #[serde(default)]
    pub cn_state_5_plus: usize,
    /// B1: CBS t-statistic threshold used (auto-selected per assay if not specified).
    #[serde(default)]
    pub cbs_t: f64,
    /// B1: CBS minimum bins per segment (auto-selected per assay if not specified).
    #[serde(default)]
    pub cbs_min_bins: usize,
    /// Which mask produced this profile, if any.
    ///
    /// A masked profile is not interpretable without this. `masked` means "declared
    /// not evidence", and what was declared depends entirely on the BED — two profiles
    /// masked with differently-derived panels make different claims while looking
    /// identical. The md5 is over the file's bytes and reproduces `md5sum`, so a reader
    /// can check which panel they have rather than trust the filename.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mask_file: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mask_md5: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mask_n_intervals: Option<usize>,
    /// Sequence the mask BED covers, which is not the same as what it removed here:
    /// intervals can fall outside the binned space or overlap the same bin.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mask_total_bp: Option<u64>,
    /// Sequence actually masked in this run, at bin resolution, and its share of the
    /// binned genome. Counted over bins, not segments — a masked run shorter than
    /// --min-gap-bins is still excluded from the evidence even though it gets no row.
    #[serde(default)]
    pub masked_bp: u64,
    #[serde(default)]
    pub masked_frac: f64,
}

// ── writers ───────────────────────────────────────────────────────────────

pub fn write_bin_counts(path: impl AsRef<Path>, bins: &[BinCount]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for b in bins {
        wtr.serialize(b)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_corrected(path: impl AsRef<Path>, bins: &[CorrectedBin]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for b in bins {
        wtr.serialize(b)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_segments(path: impl AsRef<Path>, segs: &[Segment]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for s in segs {
        wtr.serialize(s)?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_cn_calls(path: impl AsRef<Path>, calls: &[CnCall]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for c in calls {
        wtr.serialize(c)?;
    }
    wtr.flush()?;
    Ok(())
}

// ── readers ───────────────────────────────────────────────────────────────

pub fn read_bin_counts(path: impl AsRef<Path>) -> Result<Vec<BinCount>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_corrected(path: impl AsRef<Path>) -> Result<Vec<CorrectedBin>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_cn_calls(path: impl AsRef<Path>) -> Result<Vec<CnCall>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn read_segments(path: impl AsRef<Path>) -> Result<Vec<Segment>> {
    let mut rdr = ReaderBuilder::new().delimiter(b'\t').from_path(path)?;
    let mut out = Vec::new();
    for result in rdr.deserialize() {
        out.push(result?);
    }
    Ok(out)
}

pub fn write_run_summary_json(path: impl AsRef<Path>, summary: &RunSummary) -> Result<()> {
    let file = File::create(path)?;
    serde_json::to_writer_pretty(file, summary)?;
    Ok(())
}

pub fn write_run_manifest_tsv(path: impl AsRef<Path>, summary: &RunSummary) -> Result<()> {
    let mut file = File::create(path)?;
    writeln!(file, "field\tvalue")?;
    writeln!(file, "sample_id\t{}", summary.sample_id)?;
    writeln!(file, "input_type\t{}", summary.input_type)?;
    writeln!(file, "input_path\t{}", summary.input_path)?;
    writeln!(file, "fasta\t{}", summary.fasta)?;
    writeln!(
        file,
        "assay\t{}",
        summary
            .assay
            .clone()
            .unwrap_or_else(|| "unknown".to_string())
    )?;
    writeln!(
        file,
        "reference\t{}",
        summary
            .reference
            .clone()
            .unwrap_or_else(|| "unknown".to_string())
    )?;
    writeln!(file, "bin_size\t{}", summary.bin_size)?;
    writeln!(file, "min_mapq\t{}", summary.min_mapq)?;
    writeln!(file, "method\t{}", summary.method)?;
    writeln!(file, "output_profile\t{}", summary.output_profile)?;
    writeln!(file, "n_bins\t{}", summary.n_bins)?;
    writeln!(file, "n_segments\t{}", summary.n_segments)?;
    writeln!(file, "n_calls\t{}", summary.n_calls)?;
    writeln!(file, "runtime_total_s\t{:.6}", summary.runtime_total_s)?;
    writeln!(file, "stage_count_s\t{:.6}", summary.stage_count_s)?;
    writeln!(file, "stage_correct_s\t{:.6}", summary.stage_correct_s)?;
    writeln!(file, "stage_segment_s\t{:.6}", summary.stage_segment_s)?;
    writeln!(file, "stage_call_s\t{:.6}", summary.stage_call_s)?;
    writeln!(file, "cn_state_0\t{}", summary.cn_state_0)?;
    writeln!(file, "cn_state_1\t{}", summary.cn_state_1)?;
    writeln!(file, "cn_state_2\t{}", summary.cn_state_2)?;
    writeln!(file, "cn_state_3\t{}", summary.cn_state_3)?;
    writeln!(file, "cn_state_4\t{}", summary.cn_state_4)?;
    writeln!(file, "cn_state_5_plus\t{}", summary.cn_state_5_plus)?;
    Ok(())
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
        std::env::temp_dir().join(format!("cnatrace_{name}_{nanos}.tsv"))
    }

    #[test]
    fn round_trip_all_tsv_types() {
        let counts = vec![BinCount {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            count: 10,
            gc: 0.42,
            status: BinStatus::Ok,
        }];
        let corrected = vec![CorrectedBin {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
            status: BinStatus::Ok,
        }];
        let segments = vec![Segment {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
            num_bins: 1,
            status: CallStatus::Called,
        }];
        let calls = vec![CnCall {
            chrom: "chr1".to_string(),
            start: 0,
            end: 50,
            log2_ratio: 0.25,
            cn_state: 2,
            status: CallStatus::Called,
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
