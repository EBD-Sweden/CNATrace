import argparse, csv, h5py, math, statistics
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--cool', required=True)
    parser.add_argument('--sample-id', required=True)
    parser.add_argument('--outdir', required=True)
    parser.add_argument('--smooth', type=int, default=3)
    parser.add_argument('--exclude-diag', type=int, default=0)
    args = parser.parse_args()

    run(args.cool, args.sample_id, args.outdir, args.smooth, args.exclude_diag)


def run(cool_path, sample_id, outdir, smooth=3, exclude_diag=0):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    corrected_path = outdir / f'{sample_id}.corrected.tsv'

    with h5py.File(cool_path, 'r') as f:
        chrom_names = [n.decode() if isinstance(n, bytes) else str(n) for n in f['chroms/name'][:]]
        bin_chrom = f['bins/chrom'][:]
        bin_start = f['bins/start'][:]
        bin_end = f['bins/end'][:]
        bin2 = f['pixels/bin2_id']
        cnt = f['pixels/count']
        offs = f['indexes/bin1_offset']

        n_bins = len(bin_start)
        vals = [0.0] * n_bins
        for i in range(n_bins):
            a = int(offs[i]); b = int(offs[i+1])
            ci = int(bin_chrom[i])
            for j, c in zip(bin2[a:b], cnt[a:b]):
                j = int(j)
                if int(bin_chrom[j]) != ci:
                    continue
                if abs(i - j) <= exclude_diag:
                    continue
                c = float(c)
                vals[i] += c
                if i != j:
                    vals[j] += c

    rows = []
    for chrom_idx, chrom in enumerate(chrom_names):
        idxs = [i for i, c in enumerate(bin_chrom) if int(c) == chrom_idx]
        if not idxs:
            continue
        chrom_vals = [vals[i] for i in idxs]
        if smooth > 1:
            radius = smooth // 2
            smooth_vals = []
            for k in range(len(chrom_vals)):
                lo = max(0, k - radius)
                hi = min(len(chrom_vals), k + radius + 1)
                window = chrom_vals[lo:hi]
                smooth_vals.append(statistics.median(window))
            chrom_vals = smooth_vals
        for i, v in zip(idxs, chrom_vals):
            rows.append((chrom, int(bin_start[i]), int(bin_end[i]), float(v)))

    nz = [v for _,_,_,v in rows if v > 0 and math.isfinite(v)]
    med = statistics.median(nz) if nz else 1.0
    with corrected_path.open('w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['chrom','start','end','log2_ratio'])
        for chrom, start, end, v in rows:
            if v <= 0 or not math.isfinite(v) or med <= 0:
                log2 = -5.0
            else:
                log2 = max(-5.0, min(5.0, math.log(v / med, 2)))
            w.writerow([chrom, start, end, round(log2, 6)])
    print(corrected_path)


if __name__ == "__main__":
    main()
