# cnunify — Nextflow Pipeline

## Design goal

This pipeline is now **manifest-first**:
- one row = one sample
- one sample = one isolated `cnunify run`
- Nextflow owns work dirs, retries, resume, and publication
- users should not need to manage temp files, split big inputs, or hand-wire per-sample commands

That makes it a better fit for:
- local batch runs
- mixed assay cohorts
- future public dataset sweeps
- AWS Batch / ECS-style container execution

## Quick start

### 1. Install Nextflow (one-time)
```bash
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
```

### 2. Build the cnunify binary (or Docker image)
```bash
# Local binary
cd /home/zee/project/CNA_detector
cargo build --release
sudo cp target/release/cnunify /usr/local/bin/

# Or build Docker image
docker build -t cnunify:latest .
```

### 3. Preferred mode: run from a samplesheet
Use `nextflow/examples/samplesheet.tsv` as a template.

```bash
nextflow run main.nf \
  --samplesheet nextflow/examples/samplesheet.tsv \
  --outdir /mnt/postgres-data/cnunify/results
```

### 4. Compatibility mode: run all BAMs in a directory
```bash
nextflow run main.nf \
  --bam_dir /mnt/postgres-data/cnunify/bam \
  --fasta /mnt/postgres-data/cnunify/ref/hg38.fa \
  --outdir /mnt/postgres-data/cnunify/results
```

## Samplesheet format

Tab-separated file with header.

Required columns:
- `sample_id`
- `input_type` → `bam`, `hic`, or `cool`
- `input_path`
- `fasta`

Optional columns:
- `bin_size`
- `method`
- `assay`
- `reference`

Example:

```tsv
sample_id	input_type	input_path	fasta	bin_size	method	assay	reference
K562_WGS	bam	/mnt/postgres-data/cnunify/bam/K562_WGS.sorted.bam	/mnt/postgres-data/cnunify/ref/hg38.fa	50000	hmm	WGS	hg38
K562_ATAC	bam	/mnt/postgres-data/cnunify/bam/K562_ATAC.sorted.bam	/mnt/postgres-data/cnunify/ref/hg38.fa	50000	hmm	ATAC	hg38
sample_hic	hic	/mnt/postgres-data/cnunify/hic/sample.hic	/mnt/postgres-data/cnunify/ref/hg38.fa	50000	hmm	HiC	hg38
```

## Output layout

For each sample, Nextflow now calls `cnunify run --output-dir ...` directly, so the binary itself owns the per-sample artifact contract. Nextflow publishes a dedicated directory under `--outdir`:

```text
results/
├── K562_WGS/
│   ├── K562_WGS.cn_profile.tsv
│   └── run_manifest.tsv
├── K562_ATAC/
│   ├── K562_ATAC.cn_profile.tsv
│   └── run_manifest.tsv
├── report.html
├── timeline.html
├── dag.svg
└── trace.txt
```

`run_manifest.tsv` and `run_summary.json` are emitted by the Rust binary itself, which makes the contract easier to reuse later in ECS / AWS Batch without requiring Nextflow-specific sidecar generation. The JSON summary now also carries per-stage runtimes and CN-state counts, which is useful for large public dataset sweeps and post-run QC.

After a larger sweep, aggregate all per-sample summaries with:

```bash
cnunify summarize-runs \
  --results-dir /path/to/results \
  --output /path/to/results/run_summaries.tsv
```

## Profiles

### Local
```bash
nextflow run main.nf -profile local --samplesheet samples.tsv --outdir results
```

### Docker
```bash
nextflow run main.nf -profile docker --samplesheet samples.tsv --outdir results
```

### Singularity
```bash
nextflow run main.nf -profile singularity --samplesheet samples.tsv --outdir results
```

### AWS Batch
```bash
nextflow run main.nf -profile awsbatch \
  --samplesheet samples.tsv \
  --outdir s3://your-bucket/cnunify-results \
  --workdir s3://your-bucket/cnunify-work \
  --aws_queue cnunify-queue \
  --aws_region us-east-1
```

## Why this is better than the old directory-glob pipeline

Old model:
- only `*.sorted.bam`
- fixed reference assumptions
- weak support for mixed assays
- hard to scale to public cohorts

Current model:
- manifest-driven
- mixed `bam` / `hic` / `cool` / `mcool` samples
- explicit per-sample metadata
- isolated work dirs and retries
- much easier to map onto public dataset sweeps and cloud execution

## Intermediate files

Nextflow stores intermediates in `work/` (or your configured cloud `workDir`).
Resume a failed run with:

```bash
nextflow run main.nf -resume ...
```
