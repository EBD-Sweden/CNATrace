//! Task 13: per-gene dosage classification.
//!
//! Joins a WGS CN profile with a paired CAGE/RNA expression table and, for each
//! protein-coding gene, assigns a CN state (largest-overlap segment) and
//! classifies its expression relative to the diploid (CN=2) baseline as
//! diploid / dosage_explained / super_dosage / compensated / discordant /
//! not_expressed.

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use anyhow::Result;

use crate::io::{read_cn_calls, CnCall};

/// Segments with log2_ratio below this are dropped (mappability floor),
/// matching the convention used by compare.rs.
const LOG2_FLOOR: f64 = -3.5;

/// Genes with mean TPM below this are treated as not expressed and skipped.
const MIN_TPM: f64 = 1.0;

/// Tolerance band around the expected log2 fold-change for "dosage_explained".
const DOSAGE_TOL: f64 = 0.5;

/// Below this absolute observed log2fc, an altered-CN gene is "compensated".
const FLAT_TOL: f64 = 0.3;

/// Pseudo-count added to TPM before taking log2 for the observed fold-change.
const TPM_PSEUDO: f64 = 0.1;

/// Canonical human chromosomes (chr1–22, chrX, chrY).
fn human_chroms() -> Vec<String> {
    let mut v: Vec<String> = (1..=22).map(|i| format!("chr{i}")).collect();
    v.push("chrX".to_string());
    v.push("chrY".to_string());
    v
}

/// Canonical mouse chromosomes (chr1–19, chrX, chrY).
fn mouse_chroms() -> Vec<String> {
    let mut v: Vec<String> = (1..=19).map(|i| format!("chr{i}")).collect();
    v.push("chrX".to_string());
    v.push("chrY".to_string());
    v
}

/// Auto-detect organism from the chrom names present. Mouse has no chr20–22.
/// Returns the canonical chromosome set to keep.
fn canonical_chroms(calls: &[CnCall], genes: &[Gene]) -> Vec<String> {
    let has_high_autosome = calls
        .iter()
        .map(|c| c.chrom.as_str())
        .chain(genes.iter().map(|g| g.chrom.as_str()))
        .any(|c| matches!(c, "chr20" | "chr21" | "chr22"));
    if has_high_autosome {
        human_chroms()
    } else {
        mouse_chroms()
    }
}

/// Normalise a chromosome name to `chr`-prefixed form (e.g. "1" → "chr1",
/// "MT" → "chrMT"). Already-prefixed names pass through unchanged.
fn normalise_chrom(raw: &str) -> String {
    if raw.starts_with("chr") {
        raw.to_string()
    } else {
        format!("chr{raw}")
    }
}

/// A protein-coding gene from the annotation BED.
#[derive(Debug, Clone)]
struct Gene {
    chrom: String,
    start: u64,
    end: u64,
    gene_id: String,
    gene_name: String,
    strand: String,
}

/// Classification category for a gene.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Category {
    Diploid,
    DosageExplained,
    SuperDosage,
    Compensated,
    Discordant,
    NotExpressed,
}

impl Category {
    fn as_str(&self) -> &'static str {
        match self {
            Category::Diploid => "diploid",
            Category::DosageExplained => "dosage_explained",
            Category::SuperDosage => "super_dosage",
            Category::Compensated => "compensated",
            Category::Discordant => "discordant",
            Category::NotExpressed => "not_expressed",
        }
    }
}

/// One fully classified gene row.
struct ClassifiedGene {
    gene_id: String,
    gene_name: String,
    chrom: String,
    start: u64,
    end: u64,
    strand: String,
    cn_state: i32,
    mean_tpm: f64,
    log2fc_obs: f64,
    log2fc_exp: f64,
    category: Category,
}

/// Read protein-coding genes from a BED with header
/// `chrom start end gene_id gene_name strand`. Chrom names are normalised to
/// `chr`-prefixed form. The header line is skipped.
fn read_gene_bed(path: &str) -> Result<Vec<Gene>> {
    let content = std::fs::read_to_string(path)?;
    let mut genes = Vec::new();
    for line in content.lines() {
        let line = line.trim_end();
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 6 {
            continue;
        }
        // Skip the header line (non-numeric start/end).
        let (start, end) = match (fields[1].parse::<u64>(), fields[2].parse::<u64>()) {
            (Ok(s), Ok(e)) => (s, e),
            _ => continue,
        };
        genes.push(Gene {
            chrom: normalise_chrom(fields[0]),
            start,
            end,
            gene_id: fields[3].to_string(),
            gene_name: fields[4].to_string(),
            strand: fields[5].to_string(),
        });
    }
    Ok(genes)
}

/// Read the expression table and return a map gene_id → mean TPM across all
/// columns whose header ends with `_tpm` (case-insensitive).
fn read_expression(path: &str) -> Result<HashMap<String, f64>> {
    let content = std::fs::read_to_string(path)?;
    let mut lines = content.lines();
    let header = lines
        .next()
        .ok_or_else(|| anyhow::anyhow!("expression file is empty: {path}"))?;
    let cols: Vec<&str> = header.split('\t').collect();

    let gene_id_idx = cols
        .iter()
        .position(|c| c.eq_ignore_ascii_case("gene_id"))
        .ok_or_else(|| anyhow::anyhow!("expression file has no 'gene_id' column: {path}"))?;

    let tpm_idx: Vec<usize> = cols
        .iter()
        .enumerate()
        .filter(|(_, c)| c.to_ascii_lowercase().ends_with("_tpm"))
        .map(|(i, _)| i)
        .collect();
    anyhow::ensure!(
        !tpm_idx.is_empty(),
        "expression file has no '*_tpm' columns: {path}"
    );

    let mut map = HashMap::new();
    for line in lines {
        if line.is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        let gene_id = match fields.get(gene_id_idx) {
            Some(g) => g.to_string(),
            None => continue,
        };
        let mut sum = 0.0;
        let mut n = 0usize;
        for &i in &tpm_idx {
            if let Some(v) = fields.get(i).and_then(|s| s.parse::<f64>().ok()) {
                sum += v;
                n += 1;
            }
        }
        if n > 0 {
            map.insert(gene_id, sum / n as f64);
        }
    }
    Ok(map)
}

/// Assign each gene the CN state of the segment with the largest overlap with
/// [gene.start, gene.end). Genes with no overlapping (kept) segment get `None`.
/// Segments below the mappability floor are excluded.
fn assign_cn_states(
    genes: &[Gene],
    calls: &[CnCall],
    keep: &[String],
) -> Vec<Option<i32>> {
    // Index kept segments by chromosome for fast lookup.
    let mut by_chrom: HashMap<&str, Vec<&CnCall>> = HashMap::new();
    for c in calls {
        if c.log2_ratio < LOG2_FLOOR {
            continue;
        }
        if keep.iter().any(|k| k == &c.chrom) {
            by_chrom.entry(c.chrom.as_str()).or_default().push(c);
        }
    }

    genes
        .iter()
        .map(|g| {
            let segs = by_chrom.get(g.chrom.as_str())?;
            let mut best_overlap = 0u64;
            let mut best_cn: Option<i32> = None;
            for s in segs {
                let overlap = g.end.min(s.end).saturating_sub(g.start.max(s.start));
                if overlap > best_overlap {
                    best_overlap = overlap;
                    best_cn = Some(s.cn_state);
                }
            }
            best_cn
        })
        .collect()
}

/// Median of a slice. Returns NaN for an empty slice.
fn median(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let mut v = values.to_vec();
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        (v[n / 2 - 1] + v[n / 2]) / 2.0
    }
}

/// Expected log2 fold-change from CN dosage alone: log2(max(cn,1)/2).
fn expected_log2fc(cn_state: i32) -> f64 {
    (cn_state.max(1) as f64 / 2.0).log2()
}

/// Classify one gene given its CN state, observed and expected log2fc, and
/// whether it is expressed (mean TPM ≥ MIN_TPM).
fn classify(cn_state: i32, obs: f64, exp: f64, expressed: bool) -> Category {
    if !expressed {
        return Category::NotExpressed;
    }
    if cn_state == 2 {
        // Diploid CN: within normal range → reference class, else discordant.
        if obs.abs() <= DOSAGE_TOL {
            return Category::Diploid;
        }
        return Category::Discordant;
    }

    // CN altered. Determine the direction of the CN change.
    let cn_gain = cn_state > 2;

    // Compensated: expression flat, or moving opposite to the CN direction.
    let flat = obs.abs() < FLAT_TOL;
    let opposes = (cn_gain && obs < 0.0) || (!cn_gain && obs > 0.0);
    if flat || opposes {
        return Category::Compensated;
    }

    // Super-dosage: a gain whose expression exceeds the expected boost.
    if cn_gain && obs > exp + DOSAGE_TOL {
        return Category::SuperDosage;
    }

    // Dosage-explained: expression tracks the expected dosage direction.
    if (obs - exp).abs() <= DOSAGE_TOL {
        return Category::DosageExplained;
    }

    // Expression changes in the CN direction but not by the expected amount.
    Category::Discordant
}

/// Per-chromosome summary row.
struct ChromSummary {
    chrom: String,
    total_genes: usize,
    expressed_genes: usize,
    diploid_n: usize,
    dosage_explained_n: usize,
    super_dosage_n: usize,
    compensated_n: usize,
    not_expressed_n: usize,
    pct_dosage_explained: f64,
    mean_cn: f64,
}

pub fn run_classify_genes(
    cn_profile: &str,
    expression: &str,
    gene_bed: &str,
    output: &str,
    summary: Option<&str>,
) -> Result<()> {
    anyhow::ensure!(
        Path::new(cn_profile).exists(),
        "--cn-profile file not found: {cn_profile}"
    );
    anyhow::ensure!(
        Path::new(expression).exists(),
        "--expression file not found: {expression}"
    );
    anyhow::ensure!(
        Path::new(gene_bed).exists(),
        "--gene-bed file not found: {gene_bed}"
    );

    let mut calls = read_cn_calls(cn_profile)?;
    for c in &mut calls {
        c.chrom = normalise_chrom(&c.chrom);
    }
    let genes = read_gene_bed(gene_bed)?;
    let expr = read_expression(expression)?;

    let keep = canonical_chroms(&calls, &genes);
    // Restrict to genes on canonical chromosomes.
    let genes: Vec<Gene> = genes
        .into_iter()
        .filter(|g| keep.iter().any(|k| k == &g.chrom))
        .collect();

    let cn_states = assign_cn_states(&genes, &calls, &keep);

    // Mean TPM per gene (0.0 when absent from the expression table).
    let mean_tpms: Vec<f64> = genes
        .iter()
        .map(|g| expr.get(&g.gene_id).copied().unwrap_or(0.0))
        .collect();

    // Diploid baseline: genome-wide median log2(TPM+1) over expressed CN=2 genes.
    let diploid_log_tpms: Vec<f64> = genes
        .iter()
        .zip(cn_states.iter())
        .zip(mean_tpms.iter())
        .filter(|((_, cn), tpm)| **cn == Some(2) && **tpm >= MIN_TPM)
        .map(|((_, _), tpm)| (tpm + 1.0).log2())
        .collect();
    // Convert the median of log2(TPM+1) back to a representative TPM for the
    // observed fold-change denominator.
    let diploid_median_log = median(&diploid_log_tpms);
    let diploid_median_tpm = if diploid_median_log.is_nan() {
        0.0
    } else {
        2f64.powf(diploid_median_log) - 1.0
    };
    let denom_log = (diploid_median_tpm + TPM_PSEUDO).log2();

    // Classify each gene.
    let mut classified: Vec<ClassifiedGene> = Vec::with_capacity(genes.len());
    for ((gene, cn_opt), &mean_tpm) in genes.iter().zip(cn_states.iter()).zip(mean_tpms.iter()) {
        let cn_state = match cn_opt {
            Some(cn) => *cn,
            None => continue, // no CN coverage → cannot classify
        };
        let expressed = mean_tpm >= MIN_TPM;
        let obs = (mean_tpm + TPM_PSEUDO).log2() - denom_log;
        let exp = expected_log2fc(cn_state);
        let category = classify(cn_state, obs, exp, expressed);
        classified.push(ClassifiedGene {
            gene_id: gene.gene_id.clone(),
            gene_name: gene.gene_name.clone(),
            chrom: gene.chrom.clone(),
            start: gene.start,
            end: gene.end,
            strand: gene.strand.clone(),
            cn_state,
            mean_tpm,
            log2fc_obs: obs,
            log2fc_exp: exp,
            category,
        });
    }

    // Write per-gene TSV.
    {
        let mut file = std::fs::File::create(output)?;
        writeln!(
            file,
            "gene_id\tgene_name\tchrom\tstart\tend\tstrand\tcn_state\tmean_tpm\tlog2fc_obs\tlog2fc_exp\tclassification"
        )?;
        for g in &classified {
            writeln!(
                file,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{}",
                g.gene_id,
                g.gene_name,
                g.chrom,
                g.start,
                g.end,
                g.strand,
                g.cn_state,
                g.mean_tpm,
                g.log2fc_obs,
                g.log2fc_exp,
                g.category.as_str()
            )?;
        }
    }

    // Per-chromosome summaries (in canonical order).
    let summaries = build_chrom_summaries(&classified, &keep);

    if let Some(summary_path) = summary {
        let mut file = std::fs::File::create(summary_path)?;
        writeln!(
            file,
            "chrom\ttotal_genes\texpressed_genes\tdiploid_n\tdosage_explained_n\tsuper_dosage_n\tcompensated_n\tnot_expressed_n\tpct_dosage_explained\tmean_cn"
        )?;
        for s in &summaries {
            writeln!(
                file,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.3}",
                s.chrom,
                s.total_genes,
                s.expressed_genes,
                s.diploid_n,
                s.dosage_explained_n,
                s.super_dosage_n,
                s.compensated_n,
                s.not_expressed_n,
                s.pct_dosage_explained,
                s.mean_cn
            )?;
        }
        eprintln!("Wrote per-chromosome summary → {summary_path}");
    }

    // stdout summary.
    let total = classified.len();
    let expressed = classified
        .iter()
        .filter(|g| g.category != Category::NotExpressed)
        .count();
    let mut breakdown: HashMap<&str, usize> = HashMap::new();
    for g in &classified {
        *breakdown.entry(g.category.as_str()).or_insert(0) += 1;
    }

    println!("cnunify classify-genes");
    println!("  Genes processed : {total}");
    println!("  Expressed       : {expressed}");
    println!("  Class breakdown :");
    for cat in [
        "diploid",
        "dosage_explained",
        "super_dosage",
        "compensated",
        "discordant",
        "not_expressed",
    ] {
        println!("    {:<18}{}", cat, breakdown.get(cat).copied().unwrap_or(0));
    }

    println!("  Key amplified chromosomes:");
    for target in ["chr5", "chr15"] {
        match summaries.iter().find(|s| s.chrom == target) {
            Some(s) => println!(
                "    {target}: {} genes ({} expressed), mean_cn={:.2}, dosage_explained={} ({:.1}%), super_dosage={}, compensated={}",
                s.total_genes,
                s.expressed_genes,
                s.mean_cn,
                s.dosage_explained_n,
                s.pct_dosage_explained,
                s.super_dosage_n,
                s.compensated_n
            ),
            None => println!("    {target}: no genes on canonical set"),
        }
    }

    eprintln!(
        "classify-genes: {} genes classified ({} expressed) → {}",
        total, expressed, output
    );

    Ok(())
}

/// Build per-chromosome summary rows in canonical chromosome order, skipping
/// chromosomes with no classified genes.
fn build_chrom_summaries(classified: &[ClassifiedGene], keep: &[String]) -> Vec<ChromSummary> {
    let mut out = Vec::new();
    for chrom in keep {
        let genes: Vec<&ClassifiedGene> =
            classified.iter().filter(|g| &g.chrom == chrom).collect();
        if genes.is_empty() {
            continue;
        }
        let total_genes = genes.len();
        let expressed_genes = genes
            .iter()
            .filter(|g| g.category != Category::NotExpressed)
            .count();
        let diploid_n = genes
            .iter()
            .filter(|g| g.category == Category::Diploid)
            .count();
        let dosage_explained_n = genes
            .iter()
            .filter(|g| g.category == Category::DosageExplained)
            .count();
        let super_dosage_n = genes
            .iter()
            .filter(|g| g.category == Category::SuperDosage)
            .count();
        let compensated_n = genes
            .iter()
            .filter(|g| g.category == Category::Compensated)
            .count();
        let not_expressed_n = genes
            .iter()
            .filter(|g| g.category == Category::NotExpressed)
            .count();
        let pct_dosage_explained = if expressed_genes > 0 {
            100.0 * dosage_explained_n as f64 / expressed_genes as f64
        } else {
            0.0
        };
        let mean_cn = genes.iter().map(|g| g.cn_state as f64).sum::<f64>() / total_genes as f64;
        out.push(ChromSummary {
            chrom: chrom.clone(),
            total_genes,
            expressed_genes,
            diploid_n,
            dosage_explained_n,
            super_dosage_n,
            compensated_n,
            not_expressed_n,
            pct_dosage_explained,
            mean_cn,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(chrom: &str, start: u64, end: u64, log2: f64, cn: i32) -> CnCall {
        CnCall {
            chrom: chrom.to_string(),
            start,
            end,
            log2_ratio: log2,
            cn_state: cn,
        }
    }

    fn gene(chrom: &str, start: u64, end: u64, id: &str) -> Gene {
        Gene {
            chrom: chrom.to_string(),
            start,
            end,
            gene_id: id.to_string(),
            gene_name: id.to_string(),
            strand: "+".to_string(),
        }
    }

    #[test]
    fn normalise_chrom_adds_prefix_when_missing() {
        assert_eq!(normalise_chrom("5"), "chr5");
        assert_eq!(normalise_chrom("chr5"), "chr5");
        assert_eq!(normalise_chrom("X"), "chrX");
    }

    #[test]
    fn expected_log2fc_matches_dosage() {
        assert!((expected_log2fc(2) - 0.0).abs() < 1e-9);
        assert!((expected_log2fc(4) - 1.0).abs() < 1e-9); // 4/2 = 2× → +1
        assert!((expected_log2fc(1) - (-1.0)).abs() < 1e-9); // 1/2 → -1
        // CN=0 is floored to 1 → log2(1/2) = -1.
        assert!((expected_log2fc(0) - (-1.0)).abs() < 1e-9);
    }

    #[test]
    fn assign_cn_uses_largest_overlap_and_floors_low_log2() {
        // Gene [0,100). Seg A [0,30) cn=3, seg B [30,100) cn=4 (larger overlap).
        let g = gene("chr1", 0, 100, "g1");
        let a = call("chr1", 0, 30, 0.5, 3);
        let b = call("chr1", 30, 100, 0.9, 4);
        let keep = vec!["chr1".to_string()];
        let states = assign_cn_states(&[g], &[a, b], &keep);
        assert_eq!(states[0], Some(4));

        // A segment below the mappability floor is ignored.
        let g2 = gene("chr1", 0, 100, "g2");
        let low = call("chr1", 0, 100, -4.0, 5);
        let states2 = assign_cn_states(&[g2], &[low], &keep);
        assert_eq!(states2[0], None);
    }

    #[test]
    fn classify_categories() {
        // Not expressed always wins.
        assert_eq!(
            classify(4, 5.0, 1.0, false),
            Category::NotExpressed
        );
        // CN=2 within band → diploid.
        assert_eq!(classify(2, 0.2, 0.0, true), Category::Diploid);
        // CN=2 well outside band → discordant.
        assert_eq!(classify(2, 1.5, 0.0, true), Category::Discordant);
        // Gain, expression tracks expected (exp=1.0, obs=1.1) → dosage_explained.
        assert_eq!(classify(4, 1.1, 1.0, true), Category::DosageExplained);
        // Gain, expression far above expected → super_dosage.
        assert_eq!(classify(4, 2.5, 1.0, true), Category::SuperDosage);
        // Gain, expression flat → compensated.
        assert_eq!(classify(4, 0.1, 1.0, true), Category::Compensated);
        // Loss, expression goes up (opposes) → compensated.
        assert_eq!(classify(1, 0.8, -1.0, true), Category::Compensated);
    }

    #[test]
    fn median_handles_even_and_odd() {
        assert!((median(&[3.0, 1.0, 2.0]) - 2.0).abs() < 1e-9);
        assert!((median(&[1.0, 2.0, 3.0, 4.0]) - 2.5).abs() < 1e-9);
        assert!(median(&[]).is_nan());
    }

    #[test]
    fn chrom_summary_counts_and_pct() {
        let mk = |cat: Category, cn: i32| ClassifiedGene {
            gene_id: "g".into(),
            gene_name: "g".into(),
            chrom: "chr5".into(),
            start: 0,
            end: 1,
            strand: "+".into(),
            cn_state: cn,
            mean_tpm: 10.0,
            log2fc_obs: 0.0,
            log2fc_exp: 0.0,
            category: cat,
        };
        let classified = vec![
            mk(Category::DosageExplained, 4),
            mk(Category::DosageExplained, 4),
            mk(Category::SuperDosage, 4),
            mk(Category::NotExpressed, 4),
        ];
        let keep = vec!["chr5".to_string()];
        let s = build_chrom_summaries(&classified, &keep);
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].total_genes, 4);
        assert_eq!(s[0].expressed_genes, 3);
        assert_eq!(s[0].dosage_explained_n, 2);
        // 2 of 3 expressed → 66.67%.
        assert!((s[0].pct_dosage_explained - 66.6667).abs() < 0.01);
        assert!((s[0].mean_cn - 4.0).abs() < 1e-9);
    }
}
