# Mini-Bioinformatics QC Pipeline

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A523.10-brightgreen)](https://www.nextflow.io/)
[![Conda](https://img.shields.io/badge/conda-environment-blue)](envs/environment.yml)
[![Docker](https://img.shields.io/badge/docker-supported-blue)](Dockerfile)

A reproducible Quality Control pipeline for **long-read sequencing data** (Oxford Nanopore / PacBio).  
It runs [NanoPlot](https://github.com/wdecoster/NanoPlot) for QC, computes per-read statistics, and generates publication-quality distribution plots.

---

## Repository structure

```
mini-bioinfo-pipeline/
├── main.nf                         # Nextflow pipeline (DSL2)
├── nextflow.config                 # Resource & profile configuration
├── Dockerfile                      # Container definition
├── envs/
│   └── environment.yml             # Conda environment
├── scripts/
│   ├── calculate_read_stats.py     # Per-read GC / length / quality
│   └── visualize_stats.py          # Distribution plots & summary stats
├── data/                           # ← place your .fastq files here
├── results/                        # auto-created by the pipeline
└── README.md
```

---

## Prerequisites

| Option | Requirement |
|--------|-------------|
| **Conda** (recommended for local) | [Miniforge](https://github.com/conda-forge/miniforge) or Miniconda |
| **Docker** | Docker Engine ≥ 20 |
| **Nextflow** | Java 11+ and `curl` |

---

## Quick Start

### 1 · Clone the repository

```bash
git clone https://github.com/<your-username>/mini-bioinfo-pipeline.git
cd mini-bioinfo-pipeline
```

### 2 · Place your FASTQ file(s) in `data/`

```bash
mkdir -p data
cp /path/to/your/reads.fastq data/
```

### 3a · Run with Conda

```bash
# Install Nextflow (once)
curl -s https://get.nextflow.io | bash

# Run pipeline
./nextflow run main.nf -profile conda
```

### 3b · Run with Docker

```bash
# Build the image (once)
docker build -t mini-bio-pipeline:1.0.0 .

# Run pipeline
nextflow run main.nf -profile docker
```

### Custom parameters

```bash
nextflow run main.nf \
    -profile conda \
    --fastq  "data/my_run/*.fastq.gz" \
    --outdir results/run_01 \
    --threads 8
```

---

## Outputs

| Path | Description |
|------|-------------|
| `results/qc/<sample>/` | NanoPlot HTML report + summary stats |
| `results/stats/<sample>_read_stats.csv` | Per-read: GC%, length, mean quality |
| `results/plots/<sample>/` | PNG plots for all three metrics |
| `results/plots/<sample>/summary_stats_<sample>.txt` | Summary statistics (mean, median, std, …) |
| `results/pipeline_report.html` | Nextflow execution report |

---

## Run scripts independently (without Nextflow)

```bash
# Activate the conda environment first
conda activate bio-qc-pipeline

# Step 1: compute statistics
python scripts/calculate_read_stats.py \
    --input  data/sample.fastq \
    --output results/sample_read_stats.csv \
    --sample sample

# Step 2: generate plots
python scripts/visualize_stats.py \
    --input  results/sample_read_stats.csv \
    --outdir results/plots/ \
    --sample sample
```

---

## Reproduce the environment

```bash
conda env create -f envs/environment.yml
conda activate bio-qc-pipeline
```

---

## Email to Professor Kılıç

---

**To:** Prof. Kılıç  
**Subject:** Long-Read Sequencing QC Results – Ready for Your Review

Dear Professor Kılıç,

I hope this message finds you well. I am writing to share the results of the quality control analysis on the long-read sequencing data you provided.

**What I did**

I built an automated analysis pipeline that examines each individual DNA read produced by the sequencer. The pipeline first runs a specialised quality-check tool (NanoPlot), specifically designed for the long-read technology your lab used. It then calculates three important measurements for every read:

1. **GC content** – the proportion of G and C letters in the DNA sequence (a basic indicator of sequence composition)
2. **Read length** – how many DNA letters each individual read contains
3. **Mean quality score** – a measure of how confident the sequencer was when "reading" each letter (higher is better; scores above Q10 are generally considered acceptable for long-read data)

**What the graphs show**

- **GC Content Distribution**: The histogram shows whether reads have a balanced or skewed nucleotide composition. A bell-shaped curve centred near 40–60% is typical for most organisms.
- **Read Length Distribution**: Because long-read data can span a wide range of lengths, this is displayed on a logarithmic scale. The peak of the distribution tells you the most common fragment size in your library.
- **Quality Score Distribution**: The majority of reads should fall above the Q7 line (marked on the graph). Reads above Q10 are considered high quality. Vertical dashed lines mark the mean and median of your data.

**Recommendation on next steps**

Based on the quality metrics, I would recommend the following before proceeding to full alignment:

- **If median quality is ≥ Q7 and read lengths are consistent with your expected insert size** → the data looks suitable for alignment. I recommend proceeding with a reference-guided alignment (e.g., Minimap2) against the relevant genome.
- **If a significant fraction of reads falls below Q7** → a filtering step (e.g., with NanoFilt) to remove low-quality reads would improve downstream results.
- **If the GC distribution shows strong biases or secondary peaks** → this could indicate contamination or adapter sequences and warrants further investigation before alignment.

I am happy to run the alignment step and provide a detailed report once you confirm you are satisfied with the read quality. Please let me know if you have any questions about the plots or would like any additional analyses.

Kind regards,  
[Your Name]

---

*Generated by the mini-bioinfo-pipeline · v1.0.0*
