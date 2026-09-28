# Upgrading to v0.8.0

Two changes alter what runs produce, and one of them changes numbers you may have
already published. Reading stays backward compatible: existing result trees keep
working, and a pre-v0.8.0 profile still renders.

---

## 1. Segments no longer bridge excluded regions

**Before:** a run of masked or no-coverage bins was dropped before CBS, and the
surrounding segment's extent stretched across it. The excluded sequence was reported at
the neighbouring segment's copy number.

**Now:** a run of `--min-gap-bins` or more consecutive masked or no-coverage bins
(default 10 = 500 kb at 50 kb bins) cuts the segmentation. The excluded span gets its own
row with `log2_ratio = -5`, `cn_state = -1`, and a `status` of `masked` or `nocov`.

**This changes published percentages.** Measured on an ENCODE K562 ChIP profile with no
mask at all:

| bucket | v0.7.2-dev | v0.8.0 |
|---|---|---|
| Hom. deletion, autosomal (CN=0) | 2.81% | 1.10% |
| Deletion, autosomal (CN=1) | 16.08% | 14.72% |
| Normal (CN=2) | 51.52% | 50.99% |
| Uncalled / unmappable | 4.90% | 6.80% |
| chrX, chrY at CN<2 | 4.67% | 6.38% |

The CN 0 drop is the substantive one. A segment flanking a centromere has genuinely low
coverage and is called CN 0; because its extent spanned the excluded centromere, the
whole span was reported as a homozygous deletion. Across 6 cell lines, CN 0 sequence
fell from 1110.2 Mb to 328.2 Mb while CN 0 *segment count* rose — large artefacts broke
into small genuine calls.

**CBS is unchanged.** Breakpoints and segment means are computed over exactly the same
usable bins as before; only the reporting is split afterwards. Per-base CN agreement
with v0.7.2-dev on the retained calls is 100.0000% on all 2,648 stored profiles.

### If you need the old numbers

`--min-gap-bins 0` reproduces v0.7.2-dev exactly — verified byte-identical on the five
columns that release wrote (1812 and 564 segments on two test profiles).

Be aware that `0` also switches off masked-region reporting, because cutting is the only
thing that emits a masked row. At `0`, `--blacklist` still removes bins from the GC fit
and from CBS, but nothing in the profile records that a region was excluded.

### Depth-floored bins are unaffected

`--min-bin-depth-fraction` bins are excluded from the evidence but do **not** cut a
segment, exactly as in v0.7.2-dev. The floor is relative to each sample's own median, so
cut points would otherwise move with sequencing depth and stop being comparable across
an atlas.

---

## 2. `--blacklist` means something different

**Before:** it zeroed counts. The masked region left the evidence but its span was
absorbed into the neighbouring segment and reported at that segment's copy number, so
masking could make a profile worse than not masking. The old help text said as much;
that claim came from a comparison against a baseline where the masked sequence silently
returned as a CN call, and it is withdrawn.

**Now:** masked regions are reported as their own rows in their own coverage bucket
("Masked (blacklisted, not evidence)"), and are excluded from the GC fit, the depth
median and CBS.

Two further changes:

- Intervals are sorted and merged on load, so an unsorted BED is fine.
- A mask whose intervals all start past the last bin of a chromosome is refused rather
  than silently doing nothing. That is what an hg38 mask applied to an mm10 run looks
  like.

`segment --blacklist` accepts the same BED and masks an existing result from its
retained `cn_bins.tsv`, with no BAM. Applying the mask there rather than at count time
means the depth median was fitted with those bins included; measured on 40 runs that
shifts the median log2 by ~0.01.

### There is no default mask

Omitting `--blacklist` masks nothing. cnunify ships no built-in panel — what counts as
"not evidence" depends on the assay, the assembly and how the panel was derived, so it
has to be supplied deliberately.

---

## 3. New trailing `status` column

`cn_bins.tsv` and `cn_profile.tsv` gain a trailing column:

```
cn_bins.tsv     status ∈ { ok, masked, nocov, lowdepth }
cn_profile.tsv  status ∈ { called, masked, nocov }
```

Before this, a blacklisted region, an assembly gap and a depth-floored bin were
indistinguishable — all three were zeroed and written as `-5`.

**For readers:** the column is appended, so anything indexing by position is unaffected,
and it is optional on read, so a pre-v0.8.0 profile renders unchanged. Readers that
require an exact column count will need updating.

`nocov` means "no reads, reason not recorded". It is **not** a claim that the region is
unmappable — a genuine homozygous deletion also has no reads. See *Known limitations* in
the changelog.

---

## 4. An absent chromosome is no longer "unmappable"

chrY in a female line has no coverage anywhere. That is a statement about dosage, not
about mappability, but it previously fell into "Uncalled / unmappable" alongside genuine
gaps such as the chrX centromere. chrY is 1.84% of hg38 against a median uncalled of
3.40% across 2,241 runs, so roughly half that figure was correct biology.

A chromosome whose called sequence covers less than 10% of its length is now counted as
reduced dosage in the sex-chromosome bucket. A gap *inside* a chromosome that is
otherwise called is not. The threshold is not delicate: measured on real runs chrY is
0.1-0.2% called, while the lowest present chromosome is 64.7% (chr22, on a run with a
9.4% mask applied) — a margin of more than six times.

This only takes effect on profiles regenerated under v0.8.0. In v0.7.2-dev a chromosome
with no usable bins emitted no rows at all, so there is nothing in an existing profile
to reclassify.

---

## 5. `run_summary.json` records the mask

New fields: `mask_file`, `mask_md5`, `mask_n_intervals`, `mask_total_bp`, `masked_bp`,
`masked_frac`. `mask_file` and the first 8 characters of the md5 also appear in the
report header and in `summarize-runs` output.

A masked profile is not interpretable without them. `masked` means whatever the panel
said it means, and two profiles masked with differently-derived panels look identical in
every other respect. The md5 is over the file's bytes and reproduces `md5sum`, so a
reader can identify the panel rather than trust a filename.

`masked_bp` is measured over bins, not taken from the BED: intervals can fall outside the
binned space or share a bin, so the BED's own span is not what was removed.

The four `mask_*` fields are omitted entirely when no mask was used; `masked_bp` and
`masked_frac` are then `0`.

`segment` writes this summary too, so the retroactive path is covered. It names the file
after its own output, stripping compound extensions, and carries the input's summary
forward when one sits beside the bins — so a re-segmented result keeps its sample
identity and `chrom_lengths` instead of losing the assembly. Following the documented
recipe puts it where `report` looks:

```bash
cnunify segment --corrected S.cn_bins.tsv --blacklist panel.bed --output S.seg.tsv
cnunify call    --segments  S.seg.tsv --output S.cn_profile.tsv
cnunify report  --profile   S.cn_profile.tsv --output S.report.html
#    -> S.run_summary.json is written by `segment` and picked up by `report`
```

With no summary beside the input, `segment` says so rather than inventing one.
