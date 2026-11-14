#!/bin/bash
# Run the Nextflow launcher as a SLURM job, with NFS copy offload disabled.
#
# Why: publishDir 'copy' can hang forever. Java's Files.copy uses
# copy_file_range(), which on these NFS 4.2 mounts becomes an async server-side
# COPY; its completion callback gets lost, so the PublishDir threads sleep in
# handle_async_copy and the run ends stuck on "Waiting for file transfers". Seen
# on the login host (norm) and on compute nodes (kermit). nocopyoffload.so makes
# copy_file_range() return ENOSYS, so the JDK falls back to sendfile(), an
# ordinary client-side copy. The compute nodes' /usr/bin/java is 11 (Nextflow 26
# needs 17+), hence the shared JDK 21.
#
# Submit from the repo root:  sbatch test_results/launch_pipeline.sbatch.sh
#SBATCH --job-name=nf-launcher
#SBATCH --partition=exbio-cpu
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=48:00:00
#SBATCH --output=test_results/launcher_%j.log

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

# Seqera Platform live monitoring: token from env or a private file (never in the repo)
SEQERA_TOKEN_FILE="$HOME/.nextflow/seqera_token"
if [[ -z "${TOWER_ACCESS_TOKEN:-}" && -r "$SEQERA_TOKEN_FILE" ]]; then
    TOWER_ACCESS_TOKEN="$(tr -d '[:space:]' < "$SEQERA_TOKEN_FILE")"
    export TOWER_ACCESS_TOKEN
fi
TOWER_ARGS=()
if [[ -n "${TOWER_ACCESS_TOKEN:-}" ]]; then
    TOWER_ARGS=(-with-tower)
fi

/nfs/home/students/l.sima/.conda/envs/magma/bin/nextflow run . \
    -profile conda,slurm \
    --input assets/samplesheet_short.csv \
    --outdir results \
    -resume $RESUME_SESSION \
    ${TOWER_ARGS[@]+"${TOWER_ARGS[@]}"} \
    -c "$REPO/custom_nextflow.config"
