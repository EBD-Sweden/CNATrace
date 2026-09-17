# Upgrading to v0.7.0

Two changes alter behaviour that scripts may depend on. Both are deliberate; neither
produces a wrong result silently — that is the point of them.

---

## 1. `cnunify report` stops instead of guessing the genome

**Before:** a profile with no `run_summary.json` rendered anyway, silently laid out on
**human** chromosome sizes. On a mouse sample that is not visibly wrong — it is a
complete-looking report with wrong numbers:

| | correct (mm10) | silent human fallback |
|---|---|---|
| CN = 2 | 54.68% | 48.26% |
| uncalled | 6.17% | 17.20% |
| genome panel | full | 11.7% blank |

**Now:** with neither a `reference` in `run_summary.json` nor `--genome`, it exits
non-zero and says what to pass.

**What breaks:** any automation that renders a profile separated from its summary and
checks the exit code. **Fix:** pass `--genome mm10` (or `mm9`/`hg38`/`hg19`), or re-run
with `cnunify run --reference mm10 …` so the summary records it.

Note `cnunify run --output <file>` previously wrote **no** `run_summary.json` at all —
only `--output-dir` did. That is also fixed in this release, so new runs carry the
reference either way.

---

## 2. `cn_bins.tsv` is named from the profile stem

**Before:** always `<sample_id>.cn_bins.tsv`, where `sample_id` is inferred from the
input BAM filename — even when `--output` put the profile somewhere with a different
stem. **Now:** named from the profile stem, so profile, bins and manifest always agree.

**`--output-dir` output is unchanged.** There `sample_id` and the profile stem are the
same, so nothing moves. Verified on real data with v0.7.0 (aarch64, wj-nano,
`OLINEU_WGS_bicro-CD16.bam`, 100 kb, MAPQ 20, loess):

```
--output-dir /tmp/…/dirmode
  → OLINEU_WGS_bicro-CD16.cn_bins.tsv        (identical to the existing file)
```

**Only `--output <path>` changes**, and the change fixes a hazard rather than creating
one:

```
--output …/OLINEU_WGS_bicro_CD16.cn_profile.tsv
  v0.6.8 → OLINEU_WGS_bicro-CD16.cn_bins.tsv   (named from the BAM, not the profile)
  v0.7.0 → OLINEU_WGS_bicro_CD16.cn_bins.tsv   (matches its own profile)
```

Under the old rule two `--output` runs from the same BAM into one directory wrote the
**same** bins filename, so the second silently overwrote the first — and `cnunify
report`, which looks for `<profile stem>.cn_bins.tsv`, silently dropped the bin layer
because no such file existed.

### State of the existing results — nothing is mismatched

An earlier scan of mine reported "3 of 18 directories affected". That was an artifact:
those three directories hold a consistent `profile`+`bins` pair **plus a second,
bins-less profile**, and the scan attributed the bins file to the wrong profile.

```
results/oli_neu_2026-05-20/OLINEU_WGS_bicro_CD16/
  OLINEU_WGS_bicro-CD16.cn_profile.tsv   2026-05-30 12:49  ┐ consistent pair
  OLINEU_WGS_bicro-CD16.cn_bins.tsv      2026-05-30 12:49  ┘
  OLINEU_WGS_bicro_CD16.cn_profile.tsv   2026-05-20 12:41    older orphan, no bins
```

`OLINEU_WGS_HKlab` and `OLINEU_WGS_Castelo-Branco_P0` show the same shape (there the
orphan is the one **without** `.clean`). In every case the bins file carries the same
timestamp as its own profile, so no figure is reading a bins file from a different run.

### Effect on the figure scripts

**None.** No manuscript figure is affected. Figure 2 is
`fig2_four_samples_25kb_final.py`, reading `results/wgs_25kb_bins/`; Figures 3, 4, 6b
and 6c read `_25kb` directories. All 19 `cn_bins` references in wj-nano's
`figs_out/_scripts/` were checked against disk: every one resolves today and every one
survives the rename.

One script on **seth** hard-codes the old names and is the superseded 100 kb variant
that `fig2_four_samples_25kb_final.py` replaced:

```
poster/scripts/fig2_four_samples_binlevel.py
  line 43:  …/OLINEU_WGS_Castelo-Branco_P0/OLINEU_WGS_Castelo-Branco_P0.clean.cn_bins.tsv
  line 44:  …/OLINEU_WGS_bicro_CD16/OLINEU_WGS_bicro-CD16.cn_bins.tsv
```

It keeps working, because upgrading renames nothing on disk — those files only change if
those profiles are regenerated **via `--output`**. Left unedited at Hao's request
(2026-09-17) while he is working on the figures. The wj-nano copies needed no change.

## Smaller changes

- **`--output` writes two extra files** into the output directory:
  `<stem>.run_manifest.tsv` and `run_summary.json`. Previously only `--output-dir` did.
  A script asserting on exact directory contents will see the new files.
- **Report engine cache path changed** to include a fingerprint of the bundled script:
  `~/.cache/cnunify/report-plotly-<plotly>-<fingerprint>/`. Costs one re-unpack (~2 s)
  per machine. Old directories are inert and can be deleted. This fixes a real bug —
  the cache was keyed on the Plotly version alone, so a machine that had run any
  earlier release kept executing *that* release's renderer after upgrading.
- **chrX legend text changed** from "chrX hemizygosity (CN<2, sex chr.)" to
  "chrX at CN<2", and the accompanying note no longer asserts a sex. Anything matching
  on that string needs updating.
