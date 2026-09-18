# Upgrading to v0.7.1

Four changes alter behaviour. Reading stays backward compatible throughout — existing
result trees keep working untouched — but three of these change what new runs *write*,
and one changes when `cnunify report` refuses.

---

## 1. `run_summary.json` and `run_manifest.tsv` are named after the sample

**Before:** `out/SAMPLE/run_summary.json`, `out/SAMPLE/run_manifest.tsv`
**Now:** `out/SAMPLE/SAMPLE.run_summary.json`, `out/SAMPLE/SAMPLE.run_manifest.tsv`

With `--output <path>` the prefix is the profile stem instead of `--sample-id`. All four
outputs now share one stem:

```
CD16-mOPC.cn_bins.tsv
CD16-mOPC.cn_profile.tsv
CD16-mOPC.run_manifest.tsv
CD16-mOPC.run_summary.json
```

**Why.** These were the only outputs without the sample in the filename, so two runs
sharing an `--output-dir` silently overwrote each other's. The first sample's profile was
then reported against the second sample's metadata. Measured before the fix: a mouse run
and a human run into one directory left a single `run_summary.json` describing the human
run, and reporting the mouse profile picked up its `chr1 = 248,956,422`. Two samples of
the *same* genome collided with no warning at all.

**What breaks:** anything that hardcodes `<dir>/run_summary.json`. Update to
`<dir>/<sample>.run_summary.json`, or glob `*.run_summary.json`.

**What does not:** reading. `cnunify report` prefers `<stem>.run_summary.json` and falls
back to the bare name; `summarize-runs` collects both spellings. Existing directories
need no migration.

## 2. `run_summary.json` records the chromosome lengths the run used

New fields `chrom_lengths` (canonical chromosomes only) and `n_other_contigs`, taken from
the BAM header — or the cooler `chroms` table for `.cool`/`.hic`. These are the lengths
the bin scaffold was built from, so they describe the profile's actual coordinate space,
and the report prefers them over any assembly name.

This means `--genome` is no longer needed for new runs whose summary sits beside the
profile. It is kept as an escape hatch, and is still the only answer for:

- a profile separated from its `run_summary.json` — which is how a mouse profile came to
  be rendered on human coordinates in the first place;
- profiles from before this release, which have no `chrom_lengths` (and sometimes no
  `reference` either);
- overriding a summary you believe is mislabelled.

A declared build is still checked against the coordinates, so a wrong `--genome` is
caught rather than silently applied, and the report's `Genome` row records that the
assembly came from the flag rather than from the run.

## 3. hg19 and mm9 render correctly — output differs from v0.7.0

v0.7.0 reduced the assembly to a boolean, so every human build used hg38 lengths and
every mouse build mm10. An hg19 report from v0.7.0 is wrong: coordinates on hg38 lengths,
CN percentages against the hg38 genome size (a fully-diploid hg19 profile came out at
**CN=2 = 100.24%**), a false `probably from another species` warning, and a `Genome`
row reading `human (hg38)` over a summary that said `hg19`.

**Regenerate any hg19 or mm9 report produced by v0.7.0.** CN calls, segments and bins
were never affected — only the report.

## 4. `--engine rust` refuses an unknown genome, and species names are refused

- `cnunify report --engine rust` now stops when it cannot determine the assembly, as the
  default engine has since v0.7.0. It previously fell back to human silently.
- `--genome human` and `--genome mouse` are now **refused**: they name a species, not a
  build, and mm9/mm10 are both mouse. Pass `hg38`, `hg19`, `mm10` or `mm9`.
- An assembly name with no size table is refused rather than mapped onto the nearest one.

## Nothing to do: the render model

`cnunify report` now resolves the profile in Rust and hands the Python renderer a JSON
render model instead of letting it re-derive the genome. This is internal — the reports
are unchanged, verified byte for byte — but two things are visible if you look:

- **`viewer/generate_report.py` accepts `--model <path>`.** `cnunify report` passes it
  automatically. Running the script by hand without it still works exactly as before.
- **A `*.render_model.json` may appear briefly** beside the output while a report is
  being written. It is deleted when rendering finishes. If you find one left behind,
  the render failed part-way.

## Smaller changes

- **`summarize-runs --format tsv` gains two columns**, `n_chrom_lengths` and
  `n_other_contigs`, appended at the end. Existing column positions are unchanged.
  (`chrom_lengths` is a map and cannot go in a TSV cell; the full map stays in the JSON
  output and in `run_summary.json`.)
- **HDF5 file locking is disabled at process start** for `.cool`/`.mcool` reads. This
  fixes intermittent `H5Fopen(): unable to lock file` failures — roughly 1 run in 3 under
  parallel access, and reported on NFS. An explicit `HDF5_USE_FILE_LOCKING` from the user
  still wins.
- **README report sizes corrected.** `--engine rust` was documented as ~100–200 kB, which
  only holds with no bin-level data; it is 3.7 MB on a 109,268-bin profile (14.4 MB for
  the Plotly default).
