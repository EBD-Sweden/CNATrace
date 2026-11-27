use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result};
use csv::WriterBuilder;

use crate::io::RunSummary;

/// One row of the aggregate table: every scalar field of RunSummary, in the same
/// order, with the two new columns appended so existing column positions do not
/// move for anything already parsing this file.
///
/// It exists because `chrom_lengths` is a map and csv cannot serialize maps —
/// serializing RunSummary directly fails the whole command with "serializing maps
/// is not supported". Listing the columns explicitly also means a future map or
/// vec field breaks the build here rather than someone's batch run.
#[derive(serde::Serialize)]
struct RunSummaryRow<'a> {
    cnatrace_version: &'a str,
    command_line: &'a str,
    sample_id: &'a str,
    input_type: &'a str,
    input_path: &'a str,
    fasta: &'a str,
    assay: Option<&'a str>,
    reference: Option<&'a str>,
    bin_size: u64,
    min_mapq: u8,
    method: &'a str,
    method_used: &'a str,
    gc_bias_r2: f64,
    gc_skipped_due_to_weak_bias: bool,
    output_profile: &'a str,
    n_bins: usize,
    n_segments: usize,
    n_calls: usize,
    runtime_total_s: f64,
    stage_count_s: f64,
    stage_correct_s: f64,
    stage_segment_s: f64,
    stage_call_s: f64,
    cn_state_0: usize,
    cn_state_1: usize,
    cn_state_2: usize,
    cn_state_3: usize,
    cn_state_4: usize,
    cn_state_5_plus: usize,
    cbs_t: f64,
    cbs_min_bins: usize,
    /// Which mask each run used. Without these a batch table cannot tell a profile
    /// masked with one panel from a profile masked with another, and "masked" means
    /// whatever the panel said it means.
    mask_file: Option<&'a str>,
    mask_md5: Option<&'a str>,
    masked_bp: u64,
    masked_frac: f64,
    n_chrom_lengths: usize,
    n_other_contigs: usize,
}

impl<'a> From<&'a RunSummary> for RunSummaryRow<'a> {
    fn from(s: &'a RunSummary) -> Self {
        Self {
            cnatrace_version: &s.cnatrace_version,
            command_line: &s.command_line,
            sample_id: &s.sample_id,
            input_type: &s.input_type,
            input_path: &s.input_path,
            fasta: &s.fasta,
            assay: s.assay.as_deref(),
            reference: s.reference.as_deref(),
            bin_size: s.bin_size,
            min_mapq: s.min_mapq,
            method: &s.method,
            method_used: &s.method_used,
            gc_bias_r2: s.gc_bias_r2,
            gc_skipped_due_to_weak_bias: s.gc_skipped_due_to_weak_bias,
            output_profile: &s.output_profile,
            n_bins: s.n_bins,
            n_segments: s.n_segments,
            n_calls: s.n_calls,
            runtime_total_s: s.runtime_total_s,
            stage_count_s: s.stage_count_s,
            stage_correct_s: s.stage_correct_s,
            stage_segment_s: s.stage_segment_s,
            stage_call_s: s.stage_call_s,
            cn_state_0: s.cn_state_0,
            cn_state_1: s.cn_state_1,
            cn_state_2: s.cn_state_2,
            cn_state_3: s.cn_state_3,
            cn_state_4: s.cn_state_4,
            cn_state_5_plus: s.cn_state_5_plus,
            cbs_t: s.cbs_t,
            cbs_min_bins: s.cbs_min_bins,
            mask_file: s.mask_file.as_deref(),
            mask_md5: s.mask_md5.as_deref(),
            masked_bp: s.masked_bp,
            masked_frac: s.masked_frac,
            n_chrom_lengths: s.chrom_lengths.len(),
            n_other_contigs: s.n_other_contigs,
        }
    }
}

pub fn collect_run_summaries(results_dir: &str) -> Result<Vec<RunSummary>> {
    let mut out = Vec::new();
    collect_recursive(Path::new(results_dir), &mut out)?;
    out.sort_by(|a, b| a.sample_id.cmp(&b.sample_id));
    Ok(out)
}

fn collect_recursive(dir: &Path, out: &mut Vec<RunSummary>) -> Result<()> {
    if !dir.exists() {
        anyhow::bail!("results directory does not exist: {}", dir.display());
    }

    for entry in fs::read_dir(dir).with_context(|| format!("failed to read {}", dir.display()))? {
        let entry = entry?;
        let path = entry.path();
        if path.is_dir() {
            collect_recursive(&path, out)?;
            continue;
        }

        // `<sample>.run_summary.json` since v0.7.1; bare `run_summary.json` before
        // that, and still written by nothing — but existing result trees are full of
        // them, so both are collected.
        let is_summary = path
            .file_name()
            .and_then(|s| s.to_str())
            .is_some_and(|n| n == "run_summary.json" || n.ends_with(".run_summary.json"));
        if is_summary {
            let text = fs::read_to_string(&path)
                .with_context(|| format!("failed to read {}", path.display()))?;
            let summary: RunSummary = serde_json::from_str(&text)
                .with_context(|| format!("failed to parse {}", path.display()))?;
            out.push(summary);
        }
    }

    Ok(())
}

pub fn write_run_summaries_tsv(path: impl AsRef<Path>, summaries: &[RunSummary]) -> Result<()> {
    let mut wtr = WriterBuilder::new().delimiter(b'\t').from_path(path)?;
    for summary in summaries {
        // `chrom_lengths` is a map, and csv cannot serialize maps — serializing
        // RunSummary directly fails the whole run with "serializing maps is not
        // supported". A table wants one scalar per column anyway, so the per-
        // chromosome detail is reduced to a count here; the full map stays in
        // run_summary.json, which is what the report reads.
        wtr.serialize(RunSummaryRow::from(summary))?;
    }
    wtr.flush()?;
    Ok(())
}

pub fn write_run_summaries_json(path: impl AsRef<Path>, summaries: &[RunSummary]) -> Result<()> {
    let text = serde_json::to_string_pretty(summaries)?;
    fs::write(path, text)?;
    Ok(())
}

pub fn default_summary_output(results_dir: &str) -> PathBuf {
    Path::new(results_dir).join("run_summaries.tsv")
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::tempdir;

    fn summary(sample_id: &str) -> RunSummary {
        RunSummary {
            chrom_lengths: Default::default(),
            n_other_contigs: 0,
            cnatrace_version: "0.0.0-test".into(),
            command_line: "cnatrace run --test".into(),
            sample_id: sample_id.to_string(),
            input_type: "bam".to_string(),
            input_path: format!("/data/{sample_id}.bam"),
            fasta: "/ref/hg38.fa".to_string(),
            assay: Some("WGS".to_string()),
            reference: Some("hg38".to_string()),
            bin_size: 50_000,
            min_mapq: 0,
            method: "hmm".to_string(),
            method_used: "hmm".to_string(),
            gc_bias_r2: 0.42,
            gc_skipped_due_to_weak_bias: false,
            output_profile: format!("/results/{sample_id}/{sample_id}.cn_profile.tsv"),
            n_bins: 2,
            n_segments: 1,
            n_calls: 1,
            runtime_total_s: 1.23,
            stage_count_s: 0.10,
            stage_correct_s: 0.50,
            stage_segment_s: 0.20,
            stage_call_s: 0.05,
            cn_state_0: 0,
            cn_state_1: 0,
            cn_state_2: 1,
            cn_state_3: 0,
            cn_state_4: 0,
            cn_state_5_plus: 0,
            cbs_t: 3.0,
            cbs_min_bins: 5,
            mask_file: None,
            mask_md5: None,
            mask_n_intervals: None,
            mask_total_bp: None,
            masked_bp: 0,
            masked_frac: 0.0,
        }
    }

    #[test]
    fn collects_nested_run_summary_files() {
        let dir = tempdir().unwrap();
        let a_dir = dir.path().join("A");
        let b_dir = dir.path().join("nested/B");
        fs::create_dir_all(&a_dir).unwrap();
        fs::create_dir_all(&b_dir).unwrap();

        fs::write(
            a_dir.join("run_summary.json"),
            serde_json::to_string(&summary("A")).unwrap(),
        )
        .unwrap();
        fs::write(
            b_dir.join("run_summary.json"),
            serde_json::to_string(&summary("B")).unwrap(),
        )
        .unwrap();

        let summaries = collect_run_summaries(dir.path().to_str().unwrap()).unwrap();
        assert_eq!(summaries.len(), 2);
        assert_eq!(summaries[0].sample_id, "A");
        assert_eq!(summaries[1].sample_id, "B");
    }

    #[test]
    fn reads_the_version_of_a_summary_written_before_the_rename() {
        let mut v = serde_json::to_value(summary("old")).unwrap();
        let obj = v.as_object_mut().unwrap();
        let version = obj.remove("cnatrace_version").unwrap();
        obj.insert("cnunify_version".into(), version);
        let s: RunSummary = serde_json::from_value(v).unwrap();
        assert_eq!(s.cnatrace_version, "0.0.0-test");
    }
}
