#!/usr/bin/env python3
"""
cnatrace — format-aware count extractor
Converts any supported input format to a counts.tsv for the cnatrace pipeline.

Supported formats:
  .bam              → samtools view + bin counting
  .cool / .mcool    → cooler 1D marginals
  .hic              → not used by the Rust mainline; handled natively in Rust

Usage:
  python3 extract_counts.py --input sample.cool --bin-size 50000 --output counts.tsv
  python3 extract_counts.py --input sample.hic  --bin-size 50000 --output counts.tsv
  python3 extract_counts.py --input sample.bam  --bin-size 50000 --output counts.tsv
"""

import argparse
import csv
import subprocess
import sys


def detect_format(path: str) -> str:
    p = path.lower()
    if p.endswith(".cool") or p.endswith(".mcool"):
        return "cool"
    if p.endswith(".hic"):
        return "hic"
    if p.endswith(".bam"):
        return "bam"
    raise ValueError(
        f"Cannot detect format from filename: {path}\n"
        "Supported extensions: .bam, .cool, .mcool, .hic"
    )


# ── .cool / .mcool ────────────────────────────────────────────────────────────

def extract_cool(path: str, bin_size: int, output: str):
    """Extract 1D marginals from a .cool or .mcool file using cooler."""
    try:
        import cooler
    except ImportError:
        sys.exit("cooler not installed. Run: pip3 install cooler")

    if path.endswith(".mcool"):
        # mcool contains multiple resolutions — pick closest to requested bin_size
        import h5py

        with h5py.File(path, "r") as f:
            resolutions = sorted(int(r) for r in f["resolutions"].keys())
        best = min(resolutions, key=lambda r: abs(r - bin_size))
        print(f"[cool] mcool resolutions: {resolutions} — using {best}bp", file=sys.stderr)
        clr = cooler.Cooler(f"{path}::resolutions/{best}")
    else:
        clr = cooler.Cooler(path)

    print(f"[cool] {path} — {clr.info['nbins']} bins at {clr.binsize}bp", file=sys.stderr)

    bins = clr.bins()[:]
    # 1D marginals via vectorised numpy sum — much faster than row iteration
    import numpy as np

    pixels = clr.pixels()[:]
    n_bins = len(bins)
    marg = np.zeros(n_bins, dtype=np.float64)
    np.add.at(marg, pixels["bin1_id"].values, pixels["count"].values)
    np.add.at(marg, pixels["bin2_id"].values, pixels["count"].values)
    # Diagonal counted twice — subtract once
    diag = pixels[pixels["bin1_id"] == pixels["bin2_id"]]
    np.subtract.at(marg, diag["bin1_id"].values, diag["count"].values)

    rows = []
    for idx, bin_row in bins.iterrows():
        chrom = str(bin_row["chrom"])
        start = int(bin_row["start"])
        end = int(bin_row["end"])
        count = int(marg[idx])
        rows.append((chrom, start, end, count))

    _write_counts(rows, output)
    print(f"[cool] Written {len(rows)} bins → {output}", file=sys.stderr)


# ── .hic (Juicer format) ──────────────────────────────────────────────────────

def extract_hic(path: str, bin_size: int, output: str):
    _ = (path, bin_size, output)
    sys.exit(".hic extraction is handled natively by the Rust cnatrace binary; Python path disabled")


# ── .bam fallback ─────────────────────────────────────────────────────────────

def extract_bam(path: str, bin_size: int, output: str):
    """Shell out to samtools for BAM counting (mirrors cnatrace count step)."""
    import collections

    print(f"[bam] Reading header...", file=sys.stderr)
    header = subprocess.check_output(["samtools", "view", "-H", path]).decode()

    chrom_sizes = {}
    for line in header.splitlines():
        if line.startswith("@SQ"):
            parts = dict(p.split(":", 1) for p in line.split("\t")[1:])
            chrom_sizes[parts["SN"]] = int(parts["LN"])

    counts = collections.defaultdict(int)
    print(f"[bam] Counting reads...", file=sys.stderr)
    proc = subprocess.Popen(["samtools", "view", "-F", "3844", path], stdout=subprocess.PIPE)
    for line in proc.stdout:
        parts = line.split(b"\t")
        chrom = parts[2].decode()
        pos = int(parts[3])
        bin_start = (pos // bin_size) * bin_size
        counts[(chrom, bin_start)] += 1
    proc.wait()

    rows = []
    for chrom, size in chrom_sizes.items():
        start = 0
        while start < size:
            end = min(start + bin_size, size)
            rows.append((chrom, start, end, counts.get((chrom, start), 0)))
            start += bin_size

    _write_counts(rows, output)
    print(f"[bam] Written {len(rows)} bins → {output}", file=sys.stderr)


# ── Shared writer ─────────────────────────────────────────────────────────────

def _write_counts(rows, output: str):
    with open(output, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["chrom", "start", "end", "count", "gc"])
        for chrom, start, end, count in rows:
            w.writerow([chrom, start, end, count, 0.0])


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    p = argparse.ArgumentParser(description="cnatrace format-aware count extractor")
    p.add_argument("--input", required=True, help="Input file (.bam, .cool, .mcool, .hic)")
    p.add_argument("--bin-size", type=int, default=50000)
    p.add_argument("--output", required=True, help="Output counts TSV")
    p.add_argument("--format", help="Override format detection (bam|cool|hic)")
    args = p.parse_args()

    fmt = args.format or detect_format(args.input)
    print(f"[cnatrace] Input format: {fmt}", file=sys.stderr)

    if fmt == "cool":
        extract_cool(args.input, args.bin_size, args.output)
    elif fmt == "hic":
        extract_hic(args.input, args.bin_size, args.output)
    elif fmt == "bam":
        extract_bam(args.input, args.bin_size, args.output)
    else:
        sys.exit(f"Unknown format: {fmt}")


if __name__ == "__main__":
    main()
