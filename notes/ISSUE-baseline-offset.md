# Issue: the log2 baseline is the genome-wide median, and a depleted tail displaces it

**Status:** open. Diagnostic agreed for v0.8.1; the correction is **not** agreed.
**Found:** 2026-09-30, from CNATrace website corpus feedback (2,648 hg38 profiles).
**Affects:** `to_log2_ratios` (`src/gc_correct.rs`), and therefore every `cn_state` in
every profile.
**Position of record:** do not adopt a correction that degrades samples which do not
have the problem.

---

## The behaviour today

`to_log2_ratios` centres log2 on the median of all bins with a non-zero corrected count.
Masked bins are excluded (they are zeroed at the count stage), but **sex chromosomes and
scaffolds are included**.

A long tail of depleted bins — dropouts, Hi-C coverage waves, over-segmentation noise —
occupies the bottom of the sorted distribution and drags the 50th percentile down into
the lower flank of the genome's bulk. The bulk then sits *above* zero, and a diploid
genome is called gained.

## The problem is real and reproduces

`4DN_4DNESOE1RAS4_4DNFIP8RKGDG` (HCT116, near-diploid), autosomes only:

| baseline computed as | value | offset from bulk | bins < −1.0 |
|---|---|---|---|
| median, all valid bins (**shipped**) | +0.000 | +0.200 | 18.0% |
| median, autosomes only | +0.029 | +0.171 | 16.4% |
| median, autosomes, mask applied | +0.040 | +0.160 | 15.7% |

Re-centring on the bulk and re-running `segment`/`call`:

| baseline | loss | normal | **gain** |
|---|---|---|---|
| plain median | 29.7% | 44.9% | **25.4%** |
| bulk (density peak, +0.155) | 33.7% | 54.3% | **12.1%** |

Corpus-wide: **295 of 2,648 runs (11.1%)** have |offset| ≥ 0.15. Gains are inflated in
near-diploid lines and not in aneuploid ones, which is the control that says this is an
artefact rather than biology:

| line | runs affected | gain (affected) | gain (rest) |
|---|---|---|---|
| SK-N-SH | 18/52 | 22.0% | 11.2% |
| IMR-90 | 6/12 | 29.4% | 4.4% |
| HCT116 | 1/85 | 21.0% | 6.2% |
| MCF-7 (aneuploid) | 34/291 | 21.3% | 22.1% |

Two secondary findings:

- **Masking does not fix it.** With the 291 Mb control-depleted panel applied, the offset
  moves only 0.171 → 0.160. The tail is not centromeric.
- **Sex chromosomes contribute 0.029 of the 0.200.** Restricting the baseline population
  to autosomes is nearly free and should happen regardless of what else is decided.
- **The fix touches `call`, not segmentation.** CBS breakpoints are invariant to a
  constant shift — measured, segment count identical (1837 both ways) and bin MAD
  identical to six decimals (0.443137). So this is cleanly separable from the
  over-segmentation issue.

---

## Why the proposed correction cannot be adopted as specified

The request was to centre on the density peak of valid autosomal bins (0.05 log2
histogram, or an iteratively re-centred trimmed median). Measured **run-to-run standard
deviation of the baseline across runs of the same cell line** (up to 25 runs per line):

| line | plain median | density peak | iterative trimmed median | bounded mode |
|---|---|---|---|---|
| K562 | 0.0049 | 0.0632 | 0.0575 | 0.0638 |
| MCF-7 | 0.0069 | 0.0640 | 0.0443 | 0.0661 |
| SK-N-SH | 0.0099 | 0.1537 | 0.1179 | 0.0944 |
| IMR-90 | 0.0188 | **0.3465** | 0.1757 | 0.0922 |
| HCT116 | 0.0062 | 0.0439 | 0.0494 | 0.0438 |
| HepG2 | 0.0091 | 0.0490 | 0.0471 | 0.0501 |

A CN step is log2(3/2) = 0.585. **IMR-90's peak baseline varies by 0.35 between runs of
the same line — more than half a copy number.** The cause is level competition: when two
CN levels carry comparable mass the histogram argmax jumps between them. Smoothing the
histogram and refining with a trimmed median inside the chosen peak does not help,
because the jump happens in the coarse argmax and the refinement only polishes whichever
level it landed on.

### Three attempts to confine the correction to affected samples, and why each fails

**1. One-sided trimmed median** — drop bins below a cut, then take an ordinary median.
Attractive because it stays a median, so it keeps the median's stability. It cannot work:

| cut | baseline | vs bulk | bins dropped |
|---|---|---|---|
| none | +0.0289 | −0.1264 | 0.0% |
| −0.75 | +0.1717 | +0.0163 | 20.1% |
| −1.0 | +0.1460 | −0.0093 | 16.4% |
| −1.5 | +0.0774 | −0.0779 | 6.8% |
| −2.0 | +0.0362 | −0.1192 | 1.0% |

The depleted tail lies between −1.5 and −0.75. **Real CN=1 loss is at exactly −1.0.** Any
cut shallow enough to correct the artefact also removes genuine single-copy sequence, so
on a deletion-rich line it would overcorrect. The two populations are not separable by
log2 value.

**2. Bounded mode search** — confine the mode search to median ± 0.40, less than one CN
step, so the estimator can only move to the nearest mode. This does fix the catastrophic
instability (IMR-90 0.3465 → 0.0922, SK-N-SH 0.1537 → 0.0944) and retains the full
correction (+0.1540 vs +0.1554). But it still leaves 0.05–0.07 baseline SD on **every**
line, including those with no bias to remove.

**3. Conditional correction** — use the mode only when it differs from the median by
≥ 0.10. This is *worse than either alternative*. It fires on 37% of runs, so within one
cell line some baselines shift by ≥ 0.10 and others do not; the within-line distribution
becomes bimodal and SD stays at 0.065. Threshold-switching manufactures variance rather
than avoiding it.

### The metric that decides it

Baseline SD is the wrong measure — a noisier but correctly-centred baseline could still
give more consistent calls. Mean pairwise **per-bin CN agreement across runs of the same
line** (8 runs, 28 pairs per line):

| line | plain median | bounded mode | delta |
|---|---|---|---|
| SK-N-SH | 67.96% | 70.57% | **+2.61** |
| IMR-90 | 54.32% | 56.33% | **+2.01** |
| HCT116 | 78.66% | 79.70% | **+1.04** |
| HepG2 | 65.17% | 64.61% | −0.56 |
| MCF-7 | 66.90% | 66.00% | −0.90 |
| K562 | 74.96% | 71.85% | **−3.12** |

The correction helps exactly the near-diploid lines that carry the artefact and hurts the
aneuploid ones. Net across six lines is +0.18 — indistinguishable from noise. K562 loses
3.1 points and is the most-represented line in the corpus at 301 runs.

**That is the overcorrection this issue exists to avoid.**

---

## Other drawbacks of any mode-based correction

- **Losses inflate.** On the example, gains fall 25.4% → 12.1% but losses rise
  29.7% → 33.5%. The depleted tail is reclassified, not explained. 47% of a near-diploid
  genome called altered remains implausible; that belongs to the over-segmentation issue.
- **A ploidy assumption becomes structural.** Centring on the bulk asserts the bulk is
  CN=2. For a genuinely triploid genome that is wrong, and no single profile can tell.
  The median shares the blind spot; the correction bakes it in.
- **It couples the baseline to the mask.** Masked bins are excluded from the baseline
  population, so two runs of the same line masked with different panels get different
  baselines. Settle the mask panel before re-running the atlas, not after.
- **Atlas-wide renumbering.** Every `cn_state` changes and every published percentage
  shifts. Needs a full re-run and an escape hatch to reproduce prior numbers.

---

## Recommendation for v0.8.1

1. **Record the diagnostic unconditionally.** `baseline_offset` (bulk − median) in
   `run_summary.json` and the report header. This is the part of the request that is
   unambiguously right, and it lets the 295 affected runs be flagged and filtered without
   changing anyone's numbers. The corpus already derives this at import as
   `cn_run.baseline_shift`; having cnunify record it removes the duplicate derivation.
2. **Restrict the baseline population to autosomes**, excluding masked / nocov /
   lowdepth. Worth 0.029 of the offset on the example, no stability cost, and correct on
   its own terms. Use `genome.rs::sex_chromosomes`, which already handles XY, ZW and the
   yeast case where `chrX` is chromosome 10.
3. **Offer the correction, do not impose it.** `--baseline median|mode`, defaulting to
   `median`. `mode` uses the bounded search from attempt 2. Document the K562 cost so the
   choice is informed.

## Open questions

- **Is cross-run agreement the right score?** It rewards consistency, not correctness —
  a uniformly wrong baseline scores perfectly. The mask decision was settled against
  DepMap segments (agreement 0.711 → 0.737, false-loss 0.121 → 0.084, Pearson r
  0.566 → 0.681). The same comparison should decide this, and would answer whether the
  K562 loss is real degradation or merely a consistency artefact.
  DepMap 24Q2 segments: `results/atlas/depmap_24q2/`.
- **Can the artefact be identified per-bin rather than per-sample?** The tail is not
  separable by log2 value, but it may be separable by spatial structure — coverage waves
  are long-wavelength and smooth, real deletions have sharp boundaries. That would allow
  excluding artefact bins from the baseline population without touching real CN=1.
- **Should near-diploid and aneuploid lines be treated differently?** The evidence splits
  cleanly along that line. Deciding it per-sample needs a ploidy estimate, which is the
  same problem one layer down.

## Reproducing

All on seth. Per-run bins, profiles and summaries under
`/mnt/postgres-data/cnunify/cnatrace-website/results/<sample_key>/`; cell-line and lab
labels in `results/atlas/mask_eval/runs.tsv` (2,241 of 2,648 runs labelled); per-run
offsets as computed by the corpus in `results/atlas/baseline_shift.tsv`; mask panel
`results/atlas/hg38.control_depleted.bed`.

Worked example throughout: `4DN_4DNESOE1RAS4_4DNFIP8RKGDG`.
