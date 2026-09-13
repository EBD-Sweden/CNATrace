# Changelog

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
