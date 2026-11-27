//! The resolved view of a profile that both report engines draw.
//!
//! Every judgement a report makes about a genome — which assembly, which sequences
//! are chromosomes, what order they go in, which are sex chromosomes, and how the CN
//! states divide up the reference — is decided here, once, and handed to whichever
//! renderer is painting. The renderers differ only in how they draw it.
//!
//! This exists because the same decisions used to be implemented twice, in
//! `report.rs` and in `viewer/generate_report.py`. Every assembly fix in v0.7.1 had
//! to be made twice, and three were made once: the refusal to guess a genome, the
//! `<sample>.run_summary.json` rename, and non-numeric chromosome names. Each of
//! those shipped as a bug on whichever engine was forgotten.

use crate::io::CallStatus;
use anyhow::{bail, Result};

/// log2 at or above which a 5+ call is drawn and counted as eight copies or more.
const AMP_HIGH_LOG2: f64 = 2.0;
use serde::Serialize;

use crate::genome::{self, plot_chromosomes, primary_sex_chromosome, sex_chromosomes};
use crate::io::CnCall;

/// Segments at or below this log2 are no-coverage, not deletions: assembly gaps,
/// repeats where `--min-mapq` removed every read, and absent chromosomes. They are
/// excluded from the CN percentages rather than counted as homozygous deletions.
const FLOOR_LOG2: f64 = -3.5;

#[derive(Serialize, Clone, Debug)]
pub struct Chromosome {
    pub name: String,
    pub length: u64,
    /// Cumulative x offset along the genome axis, for chromosomes actually present.
    pub offset: u64,
    pub present: bool,
}

#[derive(Serialize, Clone, Debug)]
pub struct RenderModel {
    /// The build, or a label when lengths were recorded for an assembly we hold no
    /// table for (`rn6`, `recorded lengths`).
    pub assembly: String,
    /// How the assembly was decided, shown in the report's Genome row.
    pub assembly_source: String,
    /// True when the coordinates do not fit the assembly — the tell for a profile
    /// resolved to the wrong build.
    pub assembly_mismatch: bool,
    pub chromosomes: Vec<Chromosome>,
    /// X and Y, or Z and W. Empty where the assembly has neither — yeast's chrX is
    /// chromosome 10, and bucketing it as a sex chromosome would move a sixteenth of
    /// that genome out of the deletion counts.
    pub sex_chromosomes: Vec<String>,
    /// The hemizygous one (X, or Z), used for the "spans N% of chrX" note.
    pub primary_sex_chromosome: Option<String>,
    /// Base pairs per bucket: 0 hom-del, 1 del, 2 sex-chromosome, 3 normal, 4 gain,
    /// 5 amp, 6 uncalled, 7 masked.
    ///
    /// Masked is its own bucket, not folded into uncalled and never into a deletion:
    /// "we declined to look here" and "there was nothing to see" are different
    /// statements, and the recurrent pericentromeric CN 0/1 calls this release
    /// removes came from conflating them.
    ///
    /// Buckets: 0 CN 0, 1 CN 1, 2 sex chromosome below CN 2, 3 CN 2, 4 CN 3,
    /// 5 CN 5–7, 6 uncalled, 7 masked, 8 CN 4, 9 >= 8 copies. 8 and 9 were added in
    /// v0.8.2 so the bar has one bucket per colour of the genome figure; the existing
    /// numbers keep their meaning, except that 4 and 5 now hold CN 3 and CN 5–7 alone.
    pub cn_bp: [u64; 10],
    /// The same as percentages of the drawn reference, which is what the report shows.
    /// Buckets sum to 100%: masked bp stays in the denominator so a profile's
    /// percentages do not move when the mask version changes.
    pub cn_pct: [f64; 10],
    /// Of the primary sex chromosome alone — the note's denominator, which must not
    /// include chrY or it would exceed 100%.
    pub primary_sex_bp: u64,
    pub reference_bp: u64,
    /// Share of the recorded assembly that is not drawn: scaffolds, organelles, and
    /// anything under the size cut. Visible in the report when it matters.
    pub excluded_pct: f64,
    pub warnings: Vec<String>,
}

/// Resolve the assembly to a set of chromosome lengths.
///
/// Order of authority: lengths recorded by the run, then a named build, then stop.
/// The recorded lengths are read *before* the name, so an assembly with no built-in
/// table cannot veto a profile that carries its own lengths.
pub fn resolve(
    recorded: &[(String, u64)],
    reference_hint: &str,
    reference_label: &str,
    genome_opt: Option<&str>,
) -> Result<(Vec<(String, u64)>, String, String)> {
    if !recorded.is_empty() && genome_opt.is_none() {
        // The *name*, not the match hint. The hint is "<reference> <fasta>" so that a
        // build can be recognised from either, but showing it renders as
        // "chm13v2.0 /ref/chm13v2.0.fa" in the report's Genome row.
        let label = if reference_label.trim().is_empty() {
            "recorded lengths".to_string()
        } else {
            reference_label.trim().to_string()
        };
        return Ok((
            plot_chromosomes(recorded),
            label,
            "chromosome lengths recorded by the run".to_string(),
        ));
    }

    let (assembly, source) = match genome_opt {
        Some(g) => (named_build(g)?, format!("--genome {g}")),
        None => match infer_build(reference_hint) {
            Some(a) => (a, "run_summary reference".to_string()),
            None => bail!(
                "cannot determine the genome for this profile.\n\
                 \x20 The report needs chromosome lengths to lay out the genome and to compute CN\n\
                 \x20 percentages. They are not inferred from chromosome names: rat has chr1-20 and\n\
                 \x20 would read as human, and a wrong assembly yields a plausible-looking but\n\
                 \x20 incorrect figure rather than an obvious error.\n\
                 \x20 Either:\n\
                 \x20   - re-run so run_summary.json records it:  cnatrace run --reference mm10 ...\n\
                 \x20   - or state it here:  cnatrace report --profile <profile.tsv> --genome mm10\n\
                 \x20 Known builds: hg19, hg38, mm10, mm9."
            ),
        },
    };
    let table: &[(&str, u64)] = match assembly.as_str() {
        "mm10" => genome::MOUSE,
        "mm9" => genome::MM9,
        "hg19" => genome::HG19,
        _ => genome::HUMAN,
    };
    Ok((
        table.iter().map(|(c, n)| (c.to_string(), *n)).collect(),
        assembly,
        source,
    ))
}

fn named_build(g: &str) -> Result<String> {
    let g = g.to_ascii_lowercase();
    Ok(match g.as_str() {
        "mm10" | "grcm38" => "mm10".into(),
        "mm9" => "mm9".into(),
        "hg38" | "grch38" => "hg38".into(),
        "hg19" | "grch37" | "hs37" | "b37" => "hg19".into(),
        // Bare "human"/"mouse" name a species, not a build; mm9 and mm10 are both
        // mouse and differ by 1.7 Mb on chr1.
        _ => bail!(
            "unsupported --genome '{g}'. Known builds: hg19, hg38, mm10, mm9. \
             A build with no size table is refused rather than mapped onto a similar \
             one — hg19 drawn on hg38 lengths misplaces every coordinate."
        ),
    })
}

fn infer_build(hint: &str) -> Option<String> {
    // mm9 before mm10 so the shorter token does not match first.
    for (token, build) in [
        ("mm9", "mm9"),
        ("mm10", "mm10"),
        ("GRCm38", "mm10"),
        ("hg19", "hg19"),
        ("GRCh37", "hg19"),
        ("hs37", "hg19"),
        ("b37", "hg19"),
        ("hg38", "hg38"),
        ("GRCh38", "hg38"),
    ] {
        if hint.contains(token) {
            return Some(build.to_string());
        }
    }
    None
}

/// Build the resolved view a renderer draws.
pub fn build(
    segments: &[CnCall],
    recorded: &[(String, u64)],
    reference_hint: &str,
    reference_label: &str,
    genome_opt: Option<&str>,
) -> Result<RenderModel> {
    let (sizes, assembly, assembly_source) =
        resolve(recorded, reference_hint, reference_label, genome_opt)?;
    let order: Vec<&str> = sizes.iter().map(|(c, _)| c.as_str()).collect();
    let sex = sex_chromosomes(&order);
    let primary = primary_sex_chromosome(&order);
    let mut warnings = Vec::new();

    let present: std::collections::HashSet<String> =
        segments.iter().map(|s| norm(&s.chrom)).collect();

    let mut chromosomes = Vec::new();
    let mut cum = 0u64;
    for (name, length) in &sizes {
        let is_present = present.contains(name);
        chromosomes.push(Chromosome {
            name: name.clone(),
            length: *length,
            offset: cum,
            present: is_present,
        });
        if is_present {
            cum += *length;
        }
    }

    // Coordinates that overrun the assembly are the reliable tell that the wrong one
    // was chosen — it is how rat-drawn-as-human and hg19-drawn-as-hg38 announce
    // themselves.
    let lookup = |c: &str| sizes.iter().find(|(n, _)| n == c).map(|(_, l)| *l);
    let mut overruns: Vec<(String, u64, u64)> = Vec::new();
    for s in segments {
        let c = norm(&s.chrom);
        if let Some(size) = lookup(&c) {
            if s.end > size {
                overruns.push((c, s.end, size));
            }
        }
    }
    overruns.sort_by(|a, b| b.1.cmp(&a.1));
    overruns.dedup_by(|a, b| a.0 == b.0);
    let assembly_mismatch = !overruns.is_empty();
    if assembly_mismatch {
        let detail: Vec<String> = overruns
            .iter()
            .take(3)
            .map(|(c, e, s)| {
                format!(
                    "{c} reaches {:.1} Mb > {:.1} Mb",
                    *e as f64 / 1e6,
                    *s as f64 / 1e6
                )
            })
            .collect();
        warnings.push(format!(
            "coordinates do not fit the {assembly} assembly: {}. This profile was probably \
             run against a different assembly — the genome plot and the CN percentages will \
             be wrong.",
            detail.join(", ")
        ));
    }

    let drawn: std::collections::HashSet<&str> = order.iter().copied().collect();
    let sex_set: std::collections::HashSet<&str> = sex.iter().map(|s| s.as_str()).collect();

    // Which chromosomes have no callable evidence anywhere?
    //
    // A chromosome with no usable bins at all is a statement about dosage — the
    // sequence is not in this genome — whereas a no-coverage span *inside* a
    // chromosome that is otherwise called is a statement about mappability. chrY in a
    // female line is the first; the chrX centromere, absent in every sample we have,
    // is the second. Bucketing both as "uncalled" merged a finding with a limitation,
    // and on a female line chrY alone is 1.84% of the reference against a median
    // uncalled of 3.40% — about half the figure readers use to judge data quality.
    //
    // This needs no sample metadata: the profile itself says whether a chromosome was
    // called anywhere.
    // A chromosome counts as absent when almost none of it is called. Not "nothing at
    // all": chrY in a female line still picks up a bin or two of mismapped reads near
    // the pseudoautosomal boundary, and one 100 kb segment out of 57.2 Mb must not
    // make the chromosome present. The separation is wide enough that the exact cut
    // does not matter: measured on real runs chrY is 0.1-0.2% called, while the lowest
    // present chromosome is 64.7% (chr22, on a run with a 9.4% mask applied).
    const ABSENT_MAX_CALLED_SHARE: f64 = 0.10;
    let absent: std::collections::HashSet<&str> = {
        let mut called_bp: std::collections::HashMap<String, u64> =
            std::collections::HashMap::new();
        for seg in segments {
            if seg.status == crate::io::CallStatus::Called && seg.log2_ratio > FLOOR_LOG2 {
                *called_bp.entry(norm(&seg.chrom)).or_insert(0) +=
                    seg.end.saturating_sub(seg.start);
            }
        }
        order
            .iter()
            .copied()
            .filter(|c| {
                let len = sizes
                    .iter()
                    .find(|(n, _)| n == c)
                    .map(|(_, l)| *l)
                    .unwrap_or(0);
                len > 0
                    && (called_bp.get(*c).copied().unwrap_or(0) as f64 / len as f64)
                        < ABSENT_MAX_CALLED_SHARE
            })
            .collect()
    };

    let mut cn_bp = [0u64; 10];
    let mut primary_sex_bp = 0u64;
    for s in segments {
        let c = norm(&s.chrom);
        if !drawn.contains(c.as_str()) {
            continue;
        }
        let len = s.end.saturating_sub(s.start);
        // Status is checked *before* the sentinel floor: a masked row carries
        // log2 = -5 by design, so testing the floor first would send every masked
        // span into uncalled and leave this bucket empty.
        if s.status == crate::io::CallStatus::Masked {
            cn_bp[7] += len;
            continue;
        }
        if s.status == crate::io::CallStatus::Nocov {
            // An absent sex chromosome counts as reduced dosage — CN 0 is < 2, so the
            // existing "chrX, chrY at CN<2" legend already covers it. Everything else
            // with no coverage stays uncalled, by subtraction, as before.
            if sex_set.contains(c.as_str()) && absent.contains(c.as_str()) {
                cn_bp[2] += len;
                if primary.as_deref() == Some(c.as_str()) {
                    primary_sex_bp += len;
                }
            }
            continue;
        }
        if s.log2_ratio < FLOOR_LOG2 {
            continue; // no coverage, in a profile with no status column
        }
        let cn = s.cn_state;
        if sex_set.contains(c.as_str()) && cn < 2 {
            cn_bp[2] += len;
            if primary.as_deref() == Some(c.as_str()) {
                primary_sex_bp += len;
            }
        } else if cn == 0 {
            cn_bp[0] += len;
        } else if cn == 1 {
            cn_bp[1] += len;
        } else if cn == 2 {
            cn_bp[3] += len;
        } else if cn == 3 {
            cn_bp[4] += len;
        } else if cn == 4 {
            cn_bp[8] += len;
        } else if s.log2_ratio >= AMP_HIGH_LOG2 {
            // `call` stops at state 5; eight copies or more is decided from log2.
            cn_bp[9] += len;
        } else {
            cn_bp[5] += len;
        }
    }
    let reference_bp: u64 = sizes.iter().map(|(_, l)| *l).sum();
    // Uncalled is what is left once everything accounted for is removed — including
    // masked, which has its own bucket but is still part of the reference.
    let accounted: u64 = cn_bp.iter().sum();
    cn_bp[6] = reference_bp.saturating_sub(accounted);
    let base = reference_bp.max(1) as f64;
    let mut cn_pct = [0.0f64; 10];
    for i in 0..10 {
        cn_pct[i] = cn_bp[i] as f64 / base * 100.0;
    }

    let recorded_total: u64 = recorded.iter().map(|(_, l)| *l).sum();
    let excluded_pct = if recorded_total > 0 {
        (1.0 - reference_bp as f64 / recorded_total as f64) * 100.0
    } else {
        0.0
    };

    Ok(RenderModel {
        assembly,
        assembly_source,
        assembly_mismatch,
        chromosomes,
        sex_chromosomes: sex,
        primary_sex_chromosome: primary,
        cn_bp,
        cn_pct,
        primary_sex_bp,
        reference_bp,
        excluded_pct,
        warnings,
    })
}

fn norm(c: &str) -> String {
    if c.starts_with("chr") {
        c.to_string()
    } else {
        format!("chr{c}")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn call(chrom: &str, start: u64, end: u64, log2: f64, cn: i32) -> CnCall {
        CnCall {
            chrom: chrom.into(),
            start,
            end,
            log2_ratio: log2,
            cn_state: cn,
            status: CallStatus::Called,
        }
    }

    #[test]
    fn recorded_lengths_outrank_a_name_with_no_table() {
        // rn6 has no built-in table; the run's own lengths must still carry it.
        let rec = vec![
            ("chr1".to_string(), 282_763_074u64),
            ("chr20".to_string(), 56_205_956),
        ];
        let (sizes, label, src) = resolve(&rec, "rn6", "rn6", None).unwrap();
        assert_eq!(sizes.len(), 2);
        assert_eq!(label, "rn6");
        assert!(src.contains("recorded"));
    }

    #[test]
    fn hg19_gets_hg19_lengths() {
        let (sizes, label, _) = resolve(&[], "hg19", "hg19", None).unwrap();
        assert_eq!(label, "hg19");
        assert_eq!(
            sizes.iter().find(|(c, _)| c == "chr1").unwrap().1,
            249_250_621
        );
    }

    #[test]
    fn nothing_to_go_on_is_an_error_not_a_guess() {
        assert!(resolve(&[], "", "", None).is_err());
        assert!(
            resolve(&[], "", "", Some("mouse")).is_err(),
            "a species is not a build"
        );
    }

    /// T2T-CHM13 is the case that proves the design: it is human, but no built-in
    /// table covers it and its chromosomes differ from hg38 by up to 12.2 Mb on chr9
    /// (+29 Mb across the genome). Recorded lengths carry it; a bare name cannot.
    #[test]
    fn t2t_works_from_recorded_lengths_and_is_refused_from_a_name() {
        let t2t = vec![
            ("chr1".to_string(), 248_387_328u64),
            ("chr9".to_string(), 150_617_247),
            ("chrX".to_string(), 154_259_566),
        ];
        let (sizes, label, src) = resolve(&t2t, "chm13v2.0", "chm13v2.0", None).unwrap();
        assert_eq!(
            sizes.iter().find(|(c, _)| c == "chr9").unwrap().1,
            150_617_247
        );
        assert_eq!(
            label, "chm13v2.0",
            "the Genome row shows the name, not the fasta path"
        );
        assert!(src.contains("recorded"));

        // Without lengths the name alone is not enough, and must not fall back to hg38.
        assert!(resolve(&[], "chm13v2.0", "chm13v2.0", None).is_err());
    }

    /// A fasta path that merely contains "GRCh38" must not silently pick hg38 for a
    /// T2T profile. It does infer hg38 — substring matching is all a name gives —
    /// but the coordinates overrun and the mismatch is flagged rather than hidden.
    #[test]
    fn a_misleading_fasta_path_is_caught_by_the_fit_check() {
        let segs = vec![call("chr9", 0, 150_617_247, 0.0, 2)]; // T2T chr9 on hg38
        let m = build(&segs, &[], " /data/GRCh38_and_T2T/chm13v2.0.fa", "", None).unwrap();
        assert_eq!(m.assembly, "hg38");
        assert!(m.assembly_mismatch, "the overrun must be flagged");
        assert!(m.warnings[0].contains("chr9"));
    }

    /// An absent chromosome and an unreadable region inside one are different claims.
    ///
    /// chrY in a female line has no usable bins anywhere: the sequence is not in this
    /// genome, which is dosage. The chrX centromere has callable chrX on both sides:
    /// that is mappability. Both arrive as `nocov` rows, and before this they both
    /// landed in "Uncalled / unmappable" — putting a finding about the cell line into
    /// the number readers use to judge data quality.
    #[test]
    fn an_absent_chromosome_is_dosage_but_a_gap_inside_one_is_not() {
        let rec = vec![
            ("chr1".to_string(), 1_000_000u64),
            ("chrX".to_string(), 1_000_000),
            ("chrY".to_string(), 1_000_000),
        ];
        let nocov = |c: &str, a: u64, b: u64| CnCall {
            chrom: c.into(),
            start: a,
            end: b,
            log2_ratio: -5.0,
            cn_state: -1,
            status: CallStatus::Nocov,
        };
        let segs = vec![
            call("chr1", 0, 1_000_000, 0.0, 2),
            // chrX is called either side of an unreadable middle
            call("chrX", 0, 400_000, -1.0, 1),
            nocov("chrX", 400_000, 600_000),
            call("chrX", 600_000, 1_000_000, -1.0, 1),
            // chrY is absent, but picks up one small called segment the way a real
            // female line does near the pseudoautosomal boundary. 2% of the
            // chromosome must not make it present.
            nocov("chrY", 0, 980_000),
            call("chrY", 980_000, 1_000_000, -1.8, 0),
        ];
        let m = build(&segs, &rec, "", "hg38", None).unwrap();
        assert_eq!(
            m.cn_bp[2], 1_800_000,
            "chrY's 0.98 Mb absent + 0.02 Mb called, plus chrX's called 0.8 Mb, \
             all belong to the sex bucket"
        );
        assert_eq!(
            m.cn_bp[6], 200_000,
            "only the chrX centromere gap is uncalled; chrY must not be counted here"
        );
    }

    /// One bucket per colour of the genome figure: CN 3 and CN 4 are separate, and so
    /// are CN 5–7 and eight copies or more, which `call` cannot tell apart (it stops at
    /// state 5) and the figure decides from log2.
    #[test]
    fn gains_and_amplifications_split_like_the_figure() {
        let rec = vec![("chr1".to_string(), 4_000_000u64)];
        let segs = vec![
            call("chr1", 0, 1_000_000, 0.58, 3),
            call("chr1", 1_000_000, 2_000_000, 1.0, 4),
            call("chr1", 2_000_000, 3_000_000, 1.6, 5),
            call("chr1", 3_000_000, 4_000_000, 2.3, 5),
        ];
        let m = build(&segs, &rec, "", "hg38", None).unwrap();
        assert_eq!(m.cn_bp[4], 1_000_000, "CN 3");
        assert_eq!(m.cn_bp[8], 1_000_000, "CN 4");
        assert_eq!(m.cn_bp[5], 1_000_000, "CN 5-7");
        assert_eq!(m.cn_bp[9], 1_000_000, ">= 8 copies, from log2 >= 2.00");
    }

    #[test]
    fn chry_counts_as_a_sex_chromosome_not_a_deletion() {
        let rec = vec![
            ("chr1".to_string(), 1_000_000u64),
            ("chrX".to_string(), 1_000_000),
            ("chrY".to_string(), 1_000_000),
        ];
        let segs = vec![
            call("chr1", 0, 1_000_000, 0.0, 2),
            call("chrX", 0, 1_000_000, -1.0, 1),
            call("chrY", 0, 1_000_000, -1.0, 1),
        ];
        let m = build(&segs, &rec, "hg38", "hg38", None).unwrap();
        assert_eq!(m.sex_chromosomes, vec!["chrX", "chrY"]);
        assert_eq!(m.cn_bp[1], 0, "no autosomal deletion");
        assert_eq!(
            m.cn_bp[2], 2_000_000,
            "both sex chromosomes in the sex bucket"
        );
        assert_eq!(
            m.primary_sex_bp, 1_000_000,
            "the note's denominator is chrX alone"
        );
    }

    #[test]
    fn overrunning_coordinates_flag_the_wrong_assembly() {
        let segs = vec![call("chr1", 0, 249_250_621, 0.0, 2)]; // hg19 chr1 on hg38
        let m = build(&segs, &[], "hg38", "hg38", None).unwrap();
        assert!(m.assembly_mismatch);
        assert!(m.warnings[0].contains("do not fit"));
    }
}
