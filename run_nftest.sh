#!/bin/bash
# Run the nf-tests of the pipeline on the exbio cluster.
#
#   bash run_nftest.sh                                   # all tests
#   bash run_nftest.sh tests/default.nf.test             # one test file
#   bash run_nftest.sh --tag vegas2                      # all tests with a tag
#   bash run_nftest.sh tests/default.nf.test --update-snapshot   # accept new outputs
#
# All arguments are passed on to `nf-test test`. Tasks run locally with the test
# profile + conda; set NFT_PROFILE=+conda,slurm to send them to SLURM instead.
# Pipeline tests run the Nextflow head process in the foreground, so start this
# from the login node inside tmux/screen.
set -euo pipefail

REPO=/nfs/home/students/j.geissner/nextflow_GWAS/nf-core-gwasgeneassocationtesting
cd "$REPO"

# nf-test and micromamba live in ~/.local/bin (conda envs are built with
# micromamba, see tests/nextflow.config).
export PATH="$HOME/.local/bin:$PATH"
for tool in nf-test micromamba; do
    if ! command -v "$tool" >/dev/null; then
        echo "$tool not found in ~/.local/bin" >&2
        exit 1
    fi
done

# publishDir 'copy' can hang forever on the exbio NFS 4.2 mounts (lost async
# server-side COPY); the shim makes Java fall back to an ordinary copy.
# See test_results/nocopyoffload/nocopyoffload.c.
export LD_PRELOAD="$REPO/test_results/nocopyoffload/nocopyoffload.so"
export NXF_OPTS='-Xms1g -Xmx4g'

# Every test gets its own work dir under .nf-test/, so without a shared cache each
# test would rebuild all conda envs. Reuse the envs of the normal runs instead.
export NXF_CONDA_CACHEDIR="$REPO/work/conda"

nf-test test --profile "${NFT_PROFILE:-+conda}" "$@"
