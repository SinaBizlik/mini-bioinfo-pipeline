# ────────────────────────────────────────────────────────────
# Dockerfile – Mini-Bioinformatics QC Pipeline
# Base image: miniforge3 (conda-forge + bioconda ready)
# ────────────────────────────────────────────────────────────
FROM condaforge/miniforge3:24.1.2-0

LABEL maintainer="your-email@example.com"
LABEL description="Long-read sequencing QC pipeline environment"
LABEL version="1.0.0"

# System dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
        procps \
        pigz \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

# Copy environment definition
COPY envs/environment.yml /tmp/environment.yml

# Create conda environment
RUN conda env create -f /tmp/environment.yml \
    && conda clean --all --yes

# Activate the environment for all subsequent commands
SHELL ["conda", "run", "-n", "bio-qc-pipeline", "/bin/bash", "-c"]

# Copy pipeline scripts
WORKDIR /pipeline
COPY scripts/ ./scripts/
COPY main.nf  ./
COPY nextflow.config ./

# Ensure scripts are executable
RUN chmod +x scripts/*.py

# Default: print pipeline help
CMD ["conda", "run", "-n", "bio-qc-pipeline", "nextflow", "run", "main.nf", "--help"]
