# Changelog

## v0.6.8 — 2026-09-13

**`hmm` removed from `--gc-method`; re-homed as `--segmenter hmm`.** It was never a
GC correction: it normalised each bin by its own fitted *depth state*, and a run of
elevated depth is exactly what an amplification looks like — so it regressed out the
signal it was meant to preserve. Measured on a test ChIP sample, only **8%** of the
chr5/chr15 amplitude survived. Unlike loess and modal it was never even passed the
GC vector.

The model itself is sound, just mis-staged: in the standard pipeline an HMM is the
*segmenter*, after GC correction. It now lives there:

```bash
cnunify run --gc-method loess --segmenter hmm ...
cnunify segment --corrected bins.tsv --segmenter hmm ...
```

Knobs: `--hmm-states` (6), `--hmm-iters` (20), `--hmm-self-trans` (0.999 — saturates
there, and that is also where amplitude is best preserved). In its proper home it
retains **~93%** of the CBS amplification amplitude (1 413 segments vs CBS's 346 on
the same sample — more granular, not signal-destroying).

`--gc-method hmm` now fails with a message pointing at `--segmenter hmm`, rather
than silently producing a flat profile. The enum variant is retained internally so
`benchmark` / `grid-search` can still evaluate it against the other methods.

**Also:** the Plotly report engine now installs atomically (staging directory +
rename), so concurrent `cnunify report` calls on a cold cache cannot interleave
writes — this matters for parallel batch runs.

## v0.6.7 — 2026-09-13

**Fixed: `hmm` GC correction destroyed per-bin signal.** `correct_hmm` returned the
Viterbi state's mean depth as the bin's corrected value. Every other method returns
`count / expected` — the bin's own measurement divided by its modelled background — so
`hmm` was discarding the measurement and quantising all bins onto `n_states` levels. On a
real ChIP sample that left **7 distinct values across 109,033 bins**: `cn_bins.tsv` carried
no per-bin signal, and plots rendered as flat lines with no data points. It also fed CBS an
already-segmented signal, inflating the segment count (1444) rather than smoothing it.
Now divides by the state mean: the same sample yields **868 distinct values**, the scatter
is back, and the segment count drops to 158. Both copies of the routine were affected.

**Changed: ChIP no longer auto-selects `hmm`.** A bare `--assay ChIP` run used to pick
`hmm`, diverging sharply from every validated ChIP result (all of which passed `loess`
explicitly). ChIP now defaults to `loess` like most assays. `hmm` remains available via
`--gc-method hmm`.

*Impact:* WGS and Hi-C results are unchanged (verified byte-identical against a stored
reference). ChIP/ATAC results produced with the old `hmm` path will differ — pin
`--gc-method` when comparing against pre-v0.6.7 output.

## v0.6.6 — 2026-09-12

- `cnunify report` now renders with **Plotly**, bundled inside the binary (only `python3`
  >= 3.9 required — no pip, venv or network). This is the renderer behind the validated
  reports, with the full feature set. The Plotly-free canvas renderer remains as
  `--engine rust`.
- Report no-coverage bins are drawn again. v0.6.5 silently dropped every bin carrying the
  `-5.0` empty-bin sentinel, so assembly gaps, MAPQ-filtered repeats and an absent chrY
  rendered as blank holes rather than a floor line.
- Reports now record the **cnunify version** and include `--min-mapq` in the reconstructed
  run command (it was omitted, so the command shown did not reproduce its own run).

## v0.6.5

- Packaging: one-line installer, portable release build, container fix.
- `cnunify baf` — allele-imbalance QC for WGS.
- `cnunify report` — self-contained HTML report in Rust.
- Assay-specific CBS defaults: ATAC/ChIP/CUTRUN `t=4.0, min_bins=8`; CUTTAG `3.5, 6`;
  WGS/HiC/RADICL `3.0, 5` (previously one generic `3.0, 5` for every assay).
