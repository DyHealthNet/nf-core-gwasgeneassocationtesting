#!/bin/bash
# Resume the nMAGMA reproduction run as a SLURM job, with NFS copy offload disabled.
#
# Why: publishDir 'copy' can hang forever on these NFS 4.2 mounts (copy_file_range
# async COPY callback gets lost). See launch_pipeline.sbatch.sh for the full
# explanation. This is the same shim, pointed at samplesheet.csv / results_nmagma_reproduction.
#
# Submit from the repo root:  sbatch test_results/launch_nmagma_reproduction.sbatch.sh
#SBATCH --job-name=nf-nmagma-launcher
#SBATCH --partition=exbio-cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=test_results/nmagma_launcher_%j.log

set -euo pipefail

REPO=/nfs/home/students/l.sima/code/nf-core-gwasgeneassociationtesting
cd "$REPO"

export NXF_JAVA_HOME=/nfs/data/cluster/software/java/21.0.6/jdk-21.0.6
export NXF_OPTS='-Xms1g -Xmx6g'
export LD_PRELOAD="$REPO/test_results/nocopyoffload/nocopyoffload.so"
# conda.useMamba needs mamba to create new module envs; it is only under
# /opt/mambaforge on the nodes. Appended so the default conda stays first.
export PATH="$PATH:/opt/mambaforge/bin"
# -resume without an id picks the latest session in .nextflow/history (even a
# `--help` run); pass RESUME_SESSION=<id> to resume a specific run.
RESUME_SESSION="${RESUME_SESSION:-}"
OUTDIR="${OUTDIR:-results_nmagma_reproduction}"

/nfs/home/students/l.sima/.conda/envs/magma/bin/nextflow run . \
    -profile conda,slurm \
    --input samplesheet.csv \
    --outdir "$OUTDIR" \
    -resume $RESUME_SESSION \
    -c "$REPO/custom_nextflow.config"
