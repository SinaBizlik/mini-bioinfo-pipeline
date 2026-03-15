#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// ============================================================
// Mini-Bioinformatics QC Pipeline for Long-Read Sequencing
// ============================================================

params.fastq   = "$projectDir/data/*.fastq"
params.outdir  = "$projectDir/results"
params.threads = 4

log.info """
    ╔══════════════════════════════════════════╗
    ║   Mini-Bioinformatics QC Pipeline        ║
    ║   Long-Read Sequencing Analysis          ║
    ╚══════════════════════════════════════════╝
    FASTQ input  : ${params.fastq}
    Output dir   : ${params.outdir}
    Threads      : ${params.threads}
    """.stripIndent()

// ── Process 1: NanoPlot QC (long-read specific) ──────────────
process NANOPLOT_QC {
    tag "$sample_id"
    publishDir "${params.outdir}/qc/${sample_id}", mode: 'copy'

    conda 'envs/environment.yml'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("nanoplot_${sample_id}/"), emit: qc_report
    path "nanoplot_${sample_id}/NanoStats.txt",           emit: nanostats

    script:
    """
    NanoPlot \\
        --fastq ${fastq} \\
        --outdir nanoplot_${sample_id} \\
        --prefix ${sample_id}_ \\
        --threads ${params.threads} \\
        --plots dot kde
    """
}

// ── Process 2: Custom Read Statistics ────────────────────────
process CALCULATE_READ_STATS {
    tag "$sample_id"
    publishDir "${params.outdir}/stats", mode: 'copy'

    conda 'envs/environment.yml'

    input:
    tuple val(sample_id), path(fastq)

    output:
    tuple val(sample_id), path("${sample_id}_read_stats.csv"), emit: stats_csv

    script:
    """
    python3 ${projectDir}/scripts/calculate_read_stats.py \\
        --input  ${fastq} \\
        --output ${sample_id}_read_stats.csv \\
        --sample ${sample_id}
    """
}

// ── Process 3: Visualisation ──────────────────────────────────
process VISUALIZE_STATS {
    tag "$sample_id"
    publishDir "${params.outdir}/plots/${sample_id}", mode: 'copy'

    conda 'envs/environment.yml'

    input:
    tuple val(sample_id), path(csv)

    output:
    path "*.png"
    path "summary_stats_${sample_id}.txt", emit: summary

    script:
    """
    python3 ${projectDir}/scripts/visualize_stats.py \\
        --input  ${csv} \\
        --outdir . \\
        --sample ${sample_id}
    """
}

// ── Workflow ──────────────────────────────────────────────────
workflow {
    // Create channel: (sample_id, fastq_path)
    reads_ch = Channel
        .fromPath(params.fastq)
        .map { file ->
            def sample = file.baseName.replaceAll(/\.fastq.*$/, '')
            return tuple(sample, file)
        }

    // Run processes
    NANOPLOT_QC(reads_ch)
    CALCULATE_READ_STATS(reads_ch)
    VISUALIZE_STATS(CALCULATE_READ_STATS.out.stats_csv)

    // Collect summary files
    VISUALIZE_STATS.out.summary
        .collectFile(name: "${params.outdir}/combined_summary.txt",
                     keepHeader: true, skip: 1)
}
