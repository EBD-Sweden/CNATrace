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

## What the full survey showed (26 assemblies, UCSC + Ensembl, incl. plants)

Adding Ensembl-style references and plants changed the conclusion. **The current filter
fails in two opposite directions, and a name-based fix fails too.**

**Failure A — misses non-numeric chromosomes** (share of assembly length kept):

| assembly | style | kept | %len |
|---|---|---|---|
| hordeum_vulgare (barley, `1H`..`7H`) | Ensembl | 0 | **0.0%** |
| triticum_aestivum (wheat, `1A`..`7D`) | Ensembl | 0 | **0.0%** |
| saccharomyces_cerevisiae (`I`..`XVI`) | Ensembl | 1 | **6.1%** |
| caenorhabditis_elegans (`I`..`V`) | Ensembl | 1 | **17.7%** |
| dm6 (`chr2L`..`chr3R`) | UCSC | 4 | **19.9%** |
| galGal6 (`chrZ`, `chrW`) | UCSC | 33 | 90.2% |

**Failure B — admits numerically-named scaffolds.** Ensembl names fly scaffolds with bare
digits (`211000022278279`, 12 kb), so the numeric whitelist keeps **1817 of 1870**
sequences while still missing `2L/2R/3L/3R` — 22.9% of the genome, polluted with 1810
tiny contigs.

**A name denylist alone does not fix it.** Tried, and it leaks on Ensembl: chicken 214/214
(`MU179268.1`…), rice 59 (`AP008246`, `Syng_TIGR_028`), fly 1823. Scaffolds do not have a
predictable name shape across sources.

**Length alone does not fix it either.** Wheat's unplaced bin `Un` is **481.0 Mb**, larger
than its smallest real chromosome (473.6 Mb).

## Recommendation

Separate the two jobs, which are currently conflated.

**1. Record everything (`src/count.rs`).** Drop the filter from the recording step: write
every contig from the BAM header / cooler `chroms` into `chrom_lengths`. That is the
profile's actual coordinate space, and recording it faithfully means a later display-rule
fix needs no re-run. Cost measured on real references: mm10 1.6 kB, hg38 ~12 kB, worst
case bosTau9 (2211 contigs) 66 kB of JSON. Cap at a few thousand entries for pathological
references. `n_other_contigs` becomes redundant.

**2. Filter at display time (`viewer/generate_report.py`).** Plot a sequence when it is
**not an obvious scaffold by name** *and* is **at least 0.5% of the largest sequence**.
Neither test alone is sufficient; together they were correct on 21 of 26 assemblies and
kept ≥95% of assembly length on all but danRer11 (80.1%, which is correct — zebrafish
genuinely has 20% in scaffolds).

| | 0.1% | 0.5% | 1.0% |
|---|---|---|---|
| assemblies matching the known chromosome count (±1) | 14 | **21** | 20 |

**3. Known edge: chicken microchromosomes.** `chr29`–`chr33` and `chrW` are below 0.5% of
`chr1`, so a bird genome loses ~1.5% of its length. Lowering to 0.1% recovers them but
re-admits Ensembl scaffolds (chicken 47 kept vs 40 real). Keep 0.5% and make the exclusion
visible: the report should state what share of the assembly is not in the CN denominator.

**4. `chrM`:** record it, never plot it. It is meaningless for CNA, and the two sides
should agree explicitly — today Rust records it and the viewer silently drops it.

## To do

1. ~~Verify the naming schemes against real reference files~~ — done, table above.
2. ~~Check Ensembl-style references and plants~~ — done; they are what ruled out the
   name-only fix.
3. Decide with Hao: adopt "record everything + filter at display on name **and** relative
   length"? Confirm the 0.5% threshold and the chicken trade-off.
4. Change `is_canonical_chrom` and `canonical_order` together — they must agree, or the
   run records chromosomes the report will not draw.
5. Add the surveyed names as test fixtures, so the rule is pinned against real data.

## Note

No CNATrace data is affected: every sample we run is mm10 or hg38/hg19. This matters for
CNATrace as a released tool that other labs install, not for the manuscript.
