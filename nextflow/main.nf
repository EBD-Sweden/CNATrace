#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * cnunify — Unified CNA Detection Pipeline
 *
 * Manifest-first execution for local runs, Nextflow, and future ECS / public
 * dataset sweeps. One sample = one isolated cnunify run.
 *
 * Usage:
 *   nextflow run main.nf \
 *     --samplesheet nextflow/examples/samplesheet.tsv \
 *     --outdir /path/to/results
 *
 * Backwards-compatible BAM directory mode still works:
 *   nextflow run main.nf \
 *     --bam_dir /path/to/bams \
 *     --fasta /path/to/ref.fa \
 *     --outdir /path/to/results
 */

params.samplesheet = null
params.bam_dir     = null
params.fasta       = null
params.bin_size    = 50000
params.method      = 'hmm'
params.outdir      = '/mnt/postgres-data/cnunify/results'
params.help        = false


def normalize_input_type(rawType) {
    def value = rawType?.toString()?.trim()?.toLowerCase()
    if (!value) error "samplesheet row missing input_type"
    if (value == 'mcool') return 'cool'
    if (!(value in ['bam', 'hic', 'cool'])) {
        error "Unsupported input_type '${value}'. Supported values: bam, hic, cool"
    }
    return value
}


def require_value(row, key) {
    def value = row[key]?.toString()?.trim()
    if (!value) error "samplesheet row missing required column '${key}'"
    return value
}


if (params.help) {
    log.info """
    ╔══════════════════════════════════════════════════════╗
    ║  cnunify — Nextflow batch runner                    ║
    ╚══════════════════════════════════════════════════════╝
    Usage:
      nextflow run main.nf [options]

    Preferred mode:
      --samplesheet FILE   Tab-separated manifest with columns:
                           sample_id, input_type, input_path, fasta
                           Optional: bin_size, method, assay, reference

    Compatibility mode:
      --bam_dir DIR        Directory of *.sorted.bam files
      --fasta FILE         Reference FASTA for --bam_dir mode

    Common options:
      --outdir DIR         Published result directory (default: ${params.outdir})
      --bin_size INT       Default bin size when not set per sample (default: ${params.bin_size})
      --method STR         Default GC correction method (default: ${params.method})
    """.stripIndent()
    exit 0
}

if (!params.samplesheet && !params.bam_dir) {
    error "Provide either --samplesheet or --bam_dir"
}

if (!params.samplesheet && !params.fasta) {
    error "--fasta is required when using --bam_dir"
}

def samples_ch

if (params.samplesheet) {
    samples_ch = Channel
        .fromPath(params.samplesheet, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { row ->
            def sampleId  = require_value(row, 'sample_id')
            def inputType = normalize_input_type(row.input_type)
            def inputPath = require_value(row, 'input_path')
            def fastaPath = row.fasta?.toString()?.trim() ?: params.fasta
            if (!fastaPath) error "samplesheet row for ${sampleId} missing fasta and no default --fasta provided"

            def binSize = row.bin_size?.toString()?.trim() ? row.bin_size.toString().trim().toInteger() : params.bin_size.toInteger()
            def method = row.method?.toString()?.trim() ?: params.method.toString()
            def assay = row.assay?.toString()?.trim() ?: 'unknown'
            def reference = row.reference?.toString()?.trim() ?: 'unknown'

            tuple(sampleId, inputType, file(inputPath), file(fastaPath), binSize, method, assay, reference)
        }
} else {
    samples_ch = Channel
        .fromPath("${params.bam_dir}/*.sorted.bam", checkIfExists: true)
        .ifEmpty { error "No *.sorted.bam files found in ${params.bam_dir}" }
        .map { bam ->
            def sampleId = bam.name.replaceAll(/\.sorted\.bam$/, '')
            tuple(sampleId, 'bam', bam, file(params.fasta), params.bin_size.toInteger(), params.method.toString(), 'unknown', 'unknown')
        }
}

process CNUNIFY_RUN {
    tag { "${sample_id}:${input_type}" }
    publishDir params.outdir, mode: 'copy', overwrite: true

    input:
    tuple val(sample_id), val(input_type), path(input_file), path(fasta), val(bin_size), val(method), val(assay), val(reference)

    output:
    tuple val(sample_id), path("${sample_id}")

    script:
    def inputArg = input_type == 'bam'
        ? "--bam ${input_file}"
        : input_type == 'hic'
            ? "--hic ${input_file}"
            : "--cool ${input_file}"

    """
    mkdir -p ${sample_id}

    cnunify run \
      ${inputArg} \
      --fasta ${fasta} \
      --bin-size ${bin_size} \
      --method ${method} \
      --output ${sample_id}/${sample_id}.cn_profile.tsv

    cat > ${sample_id}/run_manifest.tsv <<EOF
field	value
sample_id	${sample_id}
input_type	${input_type}
input_file	${input_file}
assay	${assay}
reference	${reference}
fasta	${fasta}
bin_size	${bin_size}
method	${method}
EOF
    """
}

workflow {
    run_ch = CNUNIFY_RUN(samples_ch)

    run_ch.view { sample_id, sample_dir ->
        "✅ ${sample_id} → ${sample_dir}/${sample_id}.cn_profile.tsv"
    }
}
