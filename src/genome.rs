//! Genome facts shared by both report engines: which assembly, which sequences count
//! as chromosomes, what order they go in, and which are sex chromosomes.
//!
//! One implementation on purpose. This logic used to live twice — here and in
//! `viewer/generate_report.py` — and every assembly fix in v0.7.1 had to be made
//! twice. Three were made once and the second copy was missed: the refusal to guess
//! a genome, the `<sample>.run_summary.json` rename, and non-numeric chromosome
//! names. Each shipped as a bug on whichever engine was forgotten.

pub const HUMAN: &[(&str, u64)] = &[
    ("chr1", 248956422),
    ("chr2", 242193529),
    ("chr3", 198295559),
    ("chr4", 190214555),
    ("chr5", 181538259),
    ("chr6", 170805979),
    ("chr7", 159345973),
    ("chr8", 145138636),
    ("chr9", 138394717),
    ("chr10", 133797422),
    ("chr11", 135086622),
    ("chr12", 133275309),
    ("chr13", 114364328),
    ("chr14", 107043718),
    ("chr15", 101991189),
    ("chr16", 90338345),
    ("chr17", 83257441),
    ("chr18", 80373285),
    ("chr19", 58617616),
    ("chr20", 64444167),
    ("chr21", 46709983),
    ("chr22", 50818468),
    ("chrX", 156040895),
    ("chrY", 57227415),
];

/// Sequences that are demonstrably not chromosomes. Small on purpose: the length
/// test below does the rest, because scaffold naming has no consistent shape across
/// sources — Ensembl names Drosophila scaffolds with bare digits.
pub fn is_scaffold_name(n: &str) -> bool {
    let l = n.to_ascii_lowercase();
    l.ends_with("_random")
        || l.starts_with("chrun")
        || l == "un"
        || l.ends_with("_alt")
        || l.ends_with("_fix")
        || l.starts_with("hla-")
        || l.contains("scaffold")
        || l.contains("contig")
        || l == "chrebv"
        || l.contains("unmapped")
        || (l.starts_with("chr") && l.contains("_hap"))
}

pub fn body(n: &str) -> &str {
    n.strip_prefix("chr")
        .or_else(|| n.strip_prefix("CHR"))
        .unwrap_or(n)
}

pub fn is_organelle(n: &str) -> bool {
    matches!(
        body(n).to_ascii_uppercase().as_str(),
        "M" | "MT" | "MITO" | "PT" | "PLTD" | "CHLOROPLAST"
    )
}

pub fn roman_value(b: &str) -> Option<u32> {
    Some(match b.to_ascii_uppercase().as_str() {
        "I" => 1,
        "II" => 2,
        "III" => 3,
        "IV" => 4,
        "V" => 5,
        "VI" => 6,
        "VII" => 7,
        "VIII" => 8,
        "IX" => 9,
        "X" => 10,
        "XI" => 11,
        "XII" => 12,
        "XIII" => 13,
        "XIV" => 14,
        "XV" => 15,
        "XVI" => 16,
        _ => return None,
    })
}

/// Sequences the genome panel draws, in order. Mirrors `plot_chromosomes` in
/// viewer/generate_report.py — see notes/ISSUE-chromosome-naming.md for the survey
/// that fixed the 0.5% threshold.
pub fn plot_chromosomes(all: &[(String, u64)]) -> Vec<(String, u64)> {
    let biggest = all.iter().map(|(_, l)| *l).max().unwrap_or(0);
    let mut keep: Vec<(String, u64)> = all
        .iter()
        .filter(|(n, l)| {
            !is_scaffold_name(n) && !is_organelle(n) && *l as f64 >= biggest as f64 * 0.005
        })
        .cloned()
        .collect();
    let roman_mode = keep.iter().any(|(n, _)| {
        matches!(
            body(n).to_ascii_uppercase().as_str(),
            "XI" | "XII" | "XIII" | "XIV" | "XV" | "XVI"
        )
    });
    keep.sort_by_key(|(n, _)| sort_key(n, roman_mode));
    keep
}

/// (class, number, suffix): numbered and roman chromosomes first, then sex
/// chromosomes, then anything else.
pub fn sort_key(n: &str, roman_mode: bool) -> (u8, u32, String) {
    let b = body(n).to_ascii_uppercase();
    if roman_mode {
        if let Some(v) = roman_value(&b) {
            return (0, v, String::new());
        }
    } else if matches!(b.as_str(), "I" | "II" | "III" | "IV" | "V") {
        return (0, roman_value(&b).unwrap_or(0), String::new());
    }
    let digits: String = b.chars().take_while(|c| c.is_ascii_digit()).collect();
    if !digits.is_empty() {
        let suffix: String = b.chars().skip(digits.len()).collect();
        if suffix.chars().all(|c| c.is_ascii_alphabetic()) {
            return (0, digits.parse().unwrap_or(0), suffix);
        }
    }
    if let Some(i) = ["X", "Y", "Z", "W"].iter().position(|s| *s == b) {
        return (1, i as u32, String::new());
    }
    (2, 0, b)
}

/// Every sex chromosome present: X and Y, or Z and W. All are hemizygous in the
/// heterogametic sex, so CN<2 on any of them is dosage, not a somatic deletion.
/// Bucketing only the primary left chrY counted as an autosomal deletion — invisible
/// on mouse, whose chrY sits on the -5 floor, but wrong for a male human sample.
pub fn sex_chromosomes(order: &[&str]) -> Vec<String> {
    let upper: Vec<String> = order.iter().map(|n| body(n).to_ascii_uppercase()).collect();
    let roman_mode = upper
        .iter()
        .any(|b| matches!(b.as_str(), "XI" | "XII" | "XIII" | "XIV" | "XV" | "XVI"));
    let zw = upper.iter().any(|b| b == "Z");
    order
        .iter()
        .filter(|n| {
            let b = body(n).to_ascii_uppercase();
            if zw {
                b == "Z" || b == "W"
            } else if roman_mode {
                false
            } else {
                b == "X" || b == "Y"
            }
        })
        .map(|n| (*n).to_string())
        .collect()
}

/// The hemizygous sex chromosome: X in XY systems, Z in ZW. None where there is
/// none — yeast's chrX is chromosome 10, and bucketing it as a sex chromosome would
/// move a sixteenth of that genome out of the deletion counts.
pub fn primary_sex_chromosome(order: &[&str]) -> Option<String> {
    let roman_mode = order.iter().any(|n| {
        matches!(
            body(n).to_ascii_uppercase().as_str(),
            "XI" | "XII" | "XIII" | "XIV" | "XV" | "XVI"
        )
    });
    if !roman_mode {
        if let Some(x) = order.iter().find(|n| body(n).eq_ignore_ascii_case("X")) {
            return Some((*x).to_string());
        }
    }
    order
        .iter()
        .find(|n| body(n).eq_ignore_ascii_case("Z"))
        .map(|n| (*n).to_string())
}

pub const HG19: &[(&str, u64)] = &[
    ("chr1", 249250621),
    ("chr2", 243199373),
    ("chr3", 198022430),
    ("chr4", 191154276),
    ("chr5", 180915260),
    ("chr6", 171115067),
    ("chr7", 159138663),
    ("chr8", 146364022),
    ("chr9", 141213431),
    ("chr10", 135534747),
    ("chr11", 135006516),
    ("chr12", 133851895),
    ("chr13", 115169878),
    ("chr14", 107349540),
    ("chr15", 102531392),
    ("chr16", 90354753),
    ("chr17", 81195210),
    ("chr18", 78077248),
    ("chr19", 59128983),
    ("chr20", 63025520),
    ("chr21", 48129895),
    ("chr22", 51304566),
    ("chrX", 155270560),
    ("chrY", 59373566),
];

pub const MM9: &[(&str, u64)] = &[
    ("chr1", 197195432),
    ("chr2", 181748087),
    ("chr3", 159599783),
    ("chr4", 155630120),
    ("chr5", 152537259),
    ("chr6", 149517037),
    ("chr7", 152524553),
    ("chr8", 131738871),
    ("chr9", 124076172),
    ("chr10", 129993255),
    ("chr11", 121843856),
    ("chr12", 121257530),
    ("chr13", 120284312),
    ("chr14", 125194864),
    ("chr15", 103494974),
    ("chr16", 98319150),
    ("chr17", 95272651),
    ("chr18", 90772031),
    ("chr19", 61342430),
    ("chrX", 166650296),
    ("chrY", 15902555),
];

pub const MOUSE: &[(&str, u64)] = &[
    ("chr1", 195471971),
    ("chr2", 182113224),
    ("chr3", 160039680),
    ("chr4", 156508116),
    ("chr5", 151834684),
    ("chr6", 149736546),
    ("chr7", 145441459),
    ("chr8", 129401213),
    ("chr9", 124595110),
    ("chr10", 130694993),
    ("chr11", 122082543),
    ("chr12", 120129022),
    ("chr13", 120421639),
    ("chr14", 124902244),
    ("chr15", 104043685),
    ("chr16", 98207768),
    ("chr17", 94987271),
    ("chr18", 90702639),
    ("chr19", 61431566),
    ("chrX", 171031299),
    ("chrY", 91744698),
];
