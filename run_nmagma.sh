#!/bin/bash

# Run the nf-core GWAS Gene Association Testing pipeline
# to reproduce the nMAGMA paper.

# WARNING: Before running, ensure that:
# 1. PGC1+Sweden is manually downloaded to /nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples/PGC1_Sweden.txt.gz
# 2. The Hi-C .tar.gz files in /nfs/data/DyHealthNet/gwasgeneassociationtesting/HIC/3DIV_hg38/ 
#    are extracted and converted to .bedpe format (the samplesheet expects .bedpe).
# NOTE:
# 1. PGC1+Sweden is ready at /nfs/data/DyHealthNet/gwasgeneassociationtesting/GWAS_examples/scz.swe.pgc1.results.v3.txt.gz
# 2. The 3DIV hg19 Hi-C datasets in /nfs/data/DyHealthNet/gwasgeneassociationtesting/HIC/3DIV_hg19/ 
#    need to be converted to .bedpe format before running Hi-C mapping rows.

nextflow run main.nf \
    -profile conda,slurm \
    -c custom_nextflow.config \
    --input samplesheet.csv \
    --outdir results_nmagma_reproduction \
    -resume
