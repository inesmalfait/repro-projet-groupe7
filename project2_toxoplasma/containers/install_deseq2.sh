#!/bin/bash
# Recipe to obtain the DESeq2 container.
# Not available in Damona, so we pull a pre-built Docker image
# and convert it to Apptainer format (.sif).
#
# Usage: bash install_deseq2.sh
# The .sif file is gitignored; delete it after use to save disk space
# and regenerate it with this script when needed.

set -e

apptainer pull deseq2.sif docker://getwilds/deseq2:1.40.2

echo "Verify with:"
echo "  apptainer exec deseq2.sif R -e \"library(DESeq2); packageVersion('DESeq2')\""
