# cnunify viewer

Two separate tools live here:

| Tool | Entry point | Port | Purpose |
|---|---|---|---|
| **Per-sample HTML report** | `generate_report.py` | — | Self-contained interactive report for one sample |
| **Multi-sample viewer** | `server.py` + `index.html` | 8900 | Browse and compare all results in a run directory |

---

## Per-sample HTML report (`generate_report.py`)

### Usage

```bash
python3 generate_report.py <cn_profile.tsv> [output.html]
```

Auto-discovers sibling files in the same directory:
- `*.cn_bins.tsv` — bin-level scatter points (optional, falls back to segments)
- `run_summary.json` — metadata (assay, reference, runtime, GC correction)

### Output

A single self-contained HTML file (~15 MB). Plotly JS is bundled inline — no internet required.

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
| **Run command card** | Reconstructed `cnunify run` command for reproducibility |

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
