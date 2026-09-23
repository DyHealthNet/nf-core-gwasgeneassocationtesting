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

/nfs/home/students/l.sima/.conda/envs/magma/bin/nextflow run . \
    -profile conda,slurm \
    --input samplesheet.csv \
    --outdir results_nmagma_reproduction \
    -resume \
    -c "$REPO/custom_nextflow.config"
