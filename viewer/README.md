# cnatrace viewer

Two separate tools live here:

| Tool | Entry point | Port | Purpose |
|---|---|---|---|
| **Per-sample HTML report** | `run_report.sh` → `generate_report.py` | — | Self-contained interactive report for one sample |
| **Multi-sample viewer** | `server.py` + `index.html` | 8900 | Browse and compare all results in a run directory |

---

## Per-sample HTML report (`generate_report.py`)

This is the **original Plotly report** — the renderer behind the validated reports on
`seth` (e.g. `CD16_report.html`). It is the reference output: richer than the
Plotly-free `cnatrace report` built into the Rust binary, and the one to use when a
report must match the existing figures.

> **Plotly is pinned to 6.6.0** (`requirements.txt`), which bundles **plotly.js v3.4.0**.
> That pair produced the validated reports. Floating the version ships a different
> plotly.js and changes the rendering — don't.

### Usage

```bash
git clone https://github.com/EBD-Sweden/CNATrace.git
cd CNATrace
./viewer/run_report.sh <SAMPLE.cn_profile.tsv> [output.html]
```

`run_report.sh` needs only **python3 >= 3.9**. On first run it installs the pinned
Plotly into `viewer/lib/` — a plain directory, no venv, no root, nothing system-wide.
Re-runs reuse it. (Calling `generate_report.py` directly also works if plotly 6.6.0
is already importable.)

**Offline workstation?** Fetch the wheels on a connected machine and copy them over —
they are pure-python, so `run_report.sh` unpacks them with the stdlib, no pip needed:

```bash
python3 -m pip download -r viewer/requirements.txt -d viewer/wheels
```

Auto-discovers sibling files in the same directory:
- `*.cn_bins.tsv` — bin-level scatter points (optional, falls back to segments).
  Produced by `cnatrace run --output-bins`.
- `run_summary.json` — metadata (assay, reference, runtime, GC correction)

### Output

A single self-contained HTML file (~15 MB). Plotly JS is bundled inline — no internet required.

### Reading it: the flat line at log2 = -5

Points on a flat line at **-5** are **no-coverage bins, not deletions** — that is the
sentinel for a bin with no usable reads: assembly N-gaps (centromeres/telomeres),
repeats where `--min-mapq` removed every read, and absent chromosomes. On `bicro-CD16`
that is 7,669 of 109,032 plotted bins, 3,666 of them chrY (a chromosome that line does
not carry). Unplaced scaffolds are not plotted, so a 1,283-segment profile draws 1,251.

### Verifying a report is correct

A correct `bicro-CD16` report contains **109,032 plotted bins, 7,669 at -5**, and
reports **plotly.js v3.4.0**. The run behind it should use the validated parameters
`--bin-size 25000 --min-mapq 20` (*not* the CLI defaults of 50 kb / MAPQ 0).

### Features


| Feature | Notes |
|---|---|
| **Interactive genome plot** | Zoom/pan by drag; double-click to reset; hover shows chrom, position, log₂ ratio, CN state |
| **Bins layer** | ~25 kb bin log₂ ratios as grey scatter (WebGL via `Scattergl` — handles 100k+ points) |
| **Segments layer** | CBS segments as colored horizontal lines (WebGL, rendered on top of bins) |
| **CN color coding** | Matches the CN distribution bar panel: grey=normal, light blue=del, dark blue=hom.del, salmon=gain, dark red=amp |
| **Legend toggles** | Bins / Segments buttons top-right; click Segments to show/hide all CN groups at once |
| **Color swatch legend** | Below the plot, explains the 5 CN color classes |
| **PNG export** | Camera icon in Plotly toolbar — exports at 3× scale for publication quality |
| **CN distribution bar** | Length-weighted % of genome in each CN class; chrX hemizygosity and chrY excluded with footnotes |
| **Run metadata card** | Assay, reference, bin size, GC correction method + r², runtime |
| **Run command card** | Reconstructed `cnatrace run` command for reproducibility |

### Segment color scheme

Segment colors match the CN distribution bar panel exactly:

| Color | Hex | CN state |
|---|---|---|
| Grey | `#9ca3af` | CN=2 Normal |
| Light blue | `#93c5fd` | CN=1 Deletion |
| Dark blue | `#1d4ed8` | CN=0 Hom. deletion |
| Salmon | `#f87171` | CN=3–4 Gain |
| Dark red | `#b91c1c` | CN≥5 Amplification |

Bin dots are rendered as medium-grey (`rgba(156,163,175,0.45)`) to provide a clear background for the colored segments.

### Species detection

Mouse genomes are auto-detected from `run_summary.json` (`reference` field: mm9/mm10/GRCm).
Mouse uses a 21-chromosome set (chr1–chr19, chrX, chrY) with GRCm38/mm10 sizes.
Human uses hg38 sizes (chr1–chr22, chrX, chrY).

### Dependencies

```bash
pip install plotly
```

---

## Multi-sample viewer (`server.py` + `index.html`)

### Start

```bash
cd viewer
uvicorn server:app --port 8900
# or
python3 -m uvicorn server:app --port 8900
```

Open `http://localhost:8900` in a browser.

### Environment variables

| Variable | Default | Description |
|---|---|---|
| `RESULTS_DIR` | `/mnt/postgres-data/cnunify/results` | Root directory scanned for CN profile TSVs |
| `CNATRACE_DIR` | `../CNATrace` | Metadata inventory directory |
| `CNATRACE_PGHOST` | `127.0.0.1` | PostgreSQL host |
| `CNATRACE_PGPORT` | `54323` | PostgreSQL port |
| `CNATRACE_PGUSER` | `admin` | PostgreSQL user |
| `CNATRACE_PGPASSWORD` | `(set in the environment)` | PostgreSQL password |
| `CNATRACE_PGDATABASE` | `postgres` | PostgreSQL database |
