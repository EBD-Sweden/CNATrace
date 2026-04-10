#!/usr/bin/env python3
"""Extract 1D per-bin marginals from a pairtools .pairs.gz file."""
import argparse, gzip, csv, sys
from collections import defaultdict

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--pairs",    required=True)
    p.add_argument("--bin-size", type=int, default=50000)
    p.add_argument("--output",   required=True)
    args = p.parse_args()

    counts = defaultdict(int)
    n_pairs = 0

    opener = gzip.open if args.pairs.endswith(".gz") else open
    with opener(args.pairs, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 5:
                continue
            try:
                chrom1, pos1 = parts[1], int(parts[2])
                chrom2, pos2 = parts[3], int(parts[4])
            except (ValueError, IndexError):
                continue
            # Count both read ends
            for chrom, pos in [(chrom1, pos1), (chrom2, pos2)]:
                if chrom in ("!", ".", "*"):
                    continue
                if not chrom.startswith("chr"):
                    chrom = "chr" + chrom
                bin_start = (pos // args.bin_size) * args.bin_size
                counts[(chrom, bin_start)] += 1
            n_pairs += 1

    print(f"[marginals] {n_pairs} pairs → {len(counts)} bins", file=sys.stderr)

    with open(args.output, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["chrom", "start", "end", "count", "gc"])
        for (chrom, start), count in sorted(counts.items()):
            w.writerow([chrom, start, start + args.bin_size, count, 0.0])

    print(f"[marginals] Written → {args.output}", file=sys.stderr)

if __name__ == "__main__":
    main()
