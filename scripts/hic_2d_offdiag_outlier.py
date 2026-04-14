#!/usr/bin/env python3
import argparse
import csv
import h5py
import math
import random
import statistics
from pathlib import Path


def reservoir_sample_update(sample, value, seen, cap, rng):
    seen += 1
    if len(sample) < cap:
        sample.append(value)
    else:
        j = rng.randint(1, seen)
        if j <= cap:
            sample[j - 1] = value
    return seen


def robust_center_scale(values):
    med = statistics.median(values)
    abs_dev = [abs(v - med) for v in values]
    mad = statistics.median(abs_dev) * 1.4826
    sorted_vals = sorted(values)
    q1 = sorted_vals[len(sorted_vals) // 4]
    q3 = sorted_vals[(3 * len(sorted_vals)) // 4]
    iqr_scale = (q3 - q1) / 1.349 if q3 > q1 else 0.0
    std_scale = statistics.pstdev(values) if len(values) > 1 else 0.0
    scale = max(mad, iqr_scale, std_scale, 0.25)
    return med, scale


def smooth_median(values, width):
    if width <= 1:
        return list(values)
    radius = width // 2
    out = []
    for i in range(len(values)):
        lo = max(0, i - radius)
        hi = min(len(values), i + radius + 1)
        out.append(statistics.median(values[lo:hi]))
    return out


def partner_counts(chrom_bins, exclude_diag):
    n = chrom_bins
    counts = []
    for i in range(n):
        lo_excl = max(0, i - exclude_diag)
        hi_excl = min(n - 1, i + exclude_diag)
        excluded = hi_excl - lo_excl + 1
        counts.append(max(0, n - excluded))
    return counts


def call_cn(log2_ratio):
    if log2_ratio < -1.10:
        return 0
    if log2_ratio < -0.40:
        return 1
    if log2_ratio <= 0.30:
        return 2
    if log2_ratio <= 0.85:
        return 3
    if log2_ratio <= 1.30:
        return 4
    return 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cool', required=True)
    ap.add_argument('--sample-id', required=True)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--exclude-diag', type=int, default=0, help='Exclude |i-j| <= this many bins')
    ap.add_argument('--smooth', type=int, default=3)
    ap.add_argument('--sample-size', type=int, default=250000)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    corrected_path = outdir / f'{args.sample_id}.corrected.tsv'
    seg_path = outdir / f'{args.sample_id}.segments.tsv'
    cn_path = outdir / f'{args.sample_id}.cn_profile.tsv'

    rng = random.Random(42)
    sample = []
    seen = 0

    with h5py.File(args.cool, 'r') as f:
        chrom_names = [n.decode() if isinstance(n, bytes) else str(n) for n in f['chroms/name'][:]]
        bin_chrom = f['bins/chrom'][:]
        bin_start = f['bins/start'][:]
        bin_end = f['bins/end'][:]
        bin2 = f['pixels/bin2_id']
        cnt = f['pixels/count']
        offs = f['indexes/bin1_offset']
        n_bins = len(bin_start)

        # Pass 1: sample observed off-diagonal cis contacts
        for i in range(n_bins):
            ci = int(bin_chrom[i])
            a = int(offs[i])
            b = int(offs[i + 1])
            for j, c in zip(bin2[a:b], cnt[a:b]):
                j = int(j)
                if int(bin_chrom[j]) != ci:
                    continue
                if abs(i - j) <= args.exclude_diag:
                    continue
                seen = reservoir_sample_update(sample, math.log1p(float(c)), seen, args.sample_size, rng)

        if not sample:
            raise SystemExit('No off-diagonal cis contacts sampled')

        med, scale = robust_center_scale(sample)
        z0 = (0.0 - med) / scale

        # Set up per-bin sums with implicit zero background
        chrom_to_idxs = {}
        for idx, c in enumerate(bin_chrom):
            chrom_to_idxs.setdefault(int(c), []).append(idx)

        sum_z = [0.0] * n_bins
        n_partners = [0] * n_bins
        for cidx, idxs in chrom_to_idxs.items():
            pc = partner_counts(len(idxs), args.exclude_diag)
            for local_i, global_i in enumerate(idxs):
                n_partners[global_i] = pc[local_i]
                sum_z[global_i] = pc[local_i] * z0

        # Pass 2: replace implicit zero background with observed z for real pixels
        for i in range(n_bins):
            ci = int(bin_chrom[i])
            a = int(offs[i])
            b = int(offs[i + 1])
            for j, c in zip(bin2[a:b], cnt[a:b]):
                j = int(j)
                if int(bin_chrom[j]) != ci:
                    continue
                if abs(i - j) <= args.exclude_diag:
                    continue
                z = (math.log1p(float(c)) - med) / scale
                delta = z - z0
                sum_z[i] += delta
                if i != j:
                    sum_z[j] += delta

        rows = []
        for cidx, idxs in chrom_to_idxs.items():
            chrom = chrom_names[cidx]
            scores = []
            meta = []
            for gi in idxs:
                denom = max(1, n_partners[gi])
                scores.append(sum_z[gi] / denom)
                meta.append((int(bin_start[gi]), int(bin_end[gi])))
            scores = smooth_median(scores, args.smooth)
            for (start, end), score in zip(meta, scores):
                rows.append((chrom, start, end, score))

    all_scores = [score for _, _, _, score in rows if math.isfinite(score)]
    center = statistics.median(all_scores) if all_scores else 0.0

    with corrected_path.open('w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['chrom', 'start', 'end', 'log2_ratio'])
        for chrom, start, end, score in rows:
            log2_ratio = max(-5.0, min(5.0, score - center))
            w.writerow([chrom, start, end, round(log2_ratio, 6)])

    # Reuse existing Rust segment + call
    import subprocess
    subprocess.run([
        '/home/zee/project/CNA_detector/target/release/cnunify', 'segment',
        '--corrected', str(corrected_path), '--output', str(seg_path)
    ], check=True)
    subprocess.run([
        '/home/zee/project/CNA_detector/target/release/cnunify', 'call',
        '--segments', str(seg_path), '--output', str(cn_path)
    ], check=True)

    print(corrected_path)
    print(cn_path)
    print(f'median_log1p={med:.6f}\trobust_scale={scale:.6f}\tzero_z={z0:.6f}')


if __name__ == '__main__':
    main()
