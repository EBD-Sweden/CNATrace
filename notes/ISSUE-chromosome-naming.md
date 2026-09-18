# Issue: the canonical-chromosome filter only understands numeric names

**Status:** open, not fixed in v0.7.1
**Found:** 2026-09-17, while answering "what if the user is not working with hg19/hg38/mm10/mm9"
**Affects:** `is_canonical_chrom` (`src/count.rs`, decides what `cnunify run` records)
and `canonical_order` (`viewer/generate_report.py`, decides what the report plots)

## The rule today

A contig counts as a chromosome if its name, with any `chr` prefix removed, is all
digits, or is `X`, `Y`, `M`, `MT`. Everything else is treated as a scaffold: counted in
`n_other_contigs`, excluded from `chrom_lengths`, and never plotted.

This is exactly right for the assemblies we use. Measured on the real reference indexes
on seth:

| reference | contigs | kept | dropped |
|---|---|---|---|
| `ref/hg38.fa.fai` | 455 | 25 | 430 `*_random`, `chrUn_*`, `*_alt` |
| `ref/mm10/mm10.fa.fai` | 66 | 22 | 44 scaffolds |
| `ecdna/aa_data_repo/mm10/mm10_noAlt.fa.fai` | 22 | 22 | 0 |

## Where it breaks

v0.7.1 removed the need for a built-in size table by recording the lengths a run used, so
a genome with no table now works — rat renders correctly. But a genome whose chromosomes
are not *numbered* still does not, because the names never pass the filter.

**Surveyed against real `chrom.sizes` files from UCSC** (fetched 2026-09-17 from
`hgdownload.soe.ucsc.edu/goldenPath/<db>/bigZips/<db>.chrom.sizes`; hg38 and mm10 match
the local `.fai` exactly, confirming the source). `%len` is the share of total assembly
length the filter keeps — the denominator every CN percentage is computed against:

| assembly | seqs | current: kept | %len | proposed: kept | %len |
|---|---|---|---|---|---|
| sacCer3 (yeast) | 17 | 2 | **6.8%** | 17 | 100.0% |
| ce11 (C. elegans) | 7 | 2 | **17.7%** | 7 | 100.0% |
| dm6 (Drosophila) | 1870 | 4 | **19.9%** | 8 | 95.7% |
| galGal6 (chicken) | 464 | 33 | **90.2%** | 35 | 98.6% |
| danRer11 (zebrafish) | 1923 | 26 | 80.1% | 26 | 80.1% |
| bosTau9 (cow) | 2211 | 31 | 96.8% | 31 | 96.8% |
| susScr11 (pig) | 613 | 21 | 97.3% | 21 | 97.3% |
| hg38 | 455 | 25 | 96.2% | 25 | 96.2% |
| hg19 | 93 | 25 | 98.7% | 25 | 98.7% |
| mm10 | 66 | 22 | 99.8% | 22 | 99.8% |
| mm39 | 61 | 22 | 99.8% | 22 | 99.8% |
| rn7 (rat) | 176 | 23 | 99.5% | 23 | 99.5% |
| canFam6 (dog) | 147 | 40 | 99.9% | 40 | 99.9% |
| xenTro10 (frog) | 167 | 11 | 99.9% | 11 | 99.9% |

The proposed rule is **identical on 10 of 14** assemblies — including every one we use —
and fixes the other four.

Two distinct failure modes today, and only one is safe:

- **Safe:** yeast and C. elegans keep so little that `chrom_lengths` is effectively empty
  or absurd; the report falls through to the name lookup, finds no table, and refuses.
- **Dangerous:** Drosophila keeps `chr4`, `chrX`, `chrY`, `chrM` — a plausible-looking
  set — so the report renders while omitting `2L/2R/3L/3R`, and computes every CN
  percentage against **19.9%** of the genome. Same class of silent-wrong result as the
  hg19 bug. Chicken is the quiet version: `chrZ` and `chrW`, the avian sex chromosomes,
  are dropped without comment.

The names the proposed rule keeps are exactly the real chromosome complements — no
scaffolds leak in:

```
dm6        8: chr2L chr2R chr3L chr3R chr4 chrX chrY chrM
sacCer3   17: chrI..chrXVI chrM
ce11       7: chrI..chrV chrX chrM
galGal6   35: chr1..chr33 chrZ chrW
hg38      25: chr1..chr22 chrX chrY chrM   (unchanged)
```

## Proposed change (not yet agreed)

Invert the rule: instead of a whitelist of numeric names, exclude what is demonstrably a
scaffold and keep the rest.

- exclude `*_random`, `chrUn_*`, `*_alt`, `*_fix`, `*_hap\d`, `HLA-*`, accession-style
  prefixes (`GL/KI/JH/KZ/KQ/ML/KN/KV/NW_/NT_/CM\d`), `scaffold*`, `contig*`, `chrEBV`
- keep everything else, so `2L`, `I`, `Z`, `W` survive without enumerating genomes
- if the keep-set still exceeds a few hundred, fall back to the numeric rule and warn

Same principle as recording lengths rather than names: describe what is there instead of
enumerating what we expect.

**Risk:** the denylist is itself a pattern list, so an unusual scaffold convention could
leak one scaffold into the plot. That is a visible, harmless extra bar, whereas the
current failure silently drops 80% of a genome — the asymmetry favours the denylist.

**Open sub-question: chrM.** Both filters keep it, but the viewer's `canonical_order`
regex (`chr(\d{1,2}|X|Y)`) drops it, and neither built-in size table contains it. So the
run records a chromosome the report never draws. Mitochondria are not usually meaningful
for CNA, so excluding it is probably right — but the two sides should agree explicitly
rather than by accident.

## To do

1. ~~Verify the naming schemes against real reference files~~ — done, table above.
2. Decide the rule with Hao. **Still open:** whether to adopt the denylist, and what to do
   about chrM.
3. Check an Ensembl-style reference (`1`, `2`, `MT`, no `chr` prefix) — not covered by the
   UCSC survey, and both filters strip the prefix, so it probably works, but untested.
4. Change `is_canonical_chrom` and `canonical_order` together — they must agree, or the
   run records chromosomes the report will not draw.
5. Add the surveyed names as test fixtures, so the rule is pinned against real data.

## Note

No CNATrace data is affected: every sample we run is mm10 or hg38/hg19. This matters for
CNATrace as a released tool that other labs install, not for the manuscript.
