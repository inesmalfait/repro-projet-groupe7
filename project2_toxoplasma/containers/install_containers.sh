#!/bin/bash
# =============================================================================
# Project 2: Toxoplasma gondii mouse brain RNA-Seq
# Container installation recipes (Apptainer via Damona)
#
# Usage: bash install_containers.sh
#
# Versions are taken from the paper (Hu et al., Front. Microbiol., 2020):
#   - Trimmomatic v0.39
#   - Salmon v1.2.0
# SRA Toolkit version is not specified in the paper; we use the only
# version available in the Damona registry (sratoolkit:3.1.0).
# =============================================================================

set -e  # stop immediately if any command fails

echo "==> Installing Trimmomatic 0.39 (paper version)..."
damona install trimmomatic:0.39.0

echo "==> Installing Salmon 1.2.0 (paper version)..."
damona install salmon:1.2.0

echo "==> Installing SRA Toolkit 3.1.0 (for fasterq-dump)..."
damona install sratoolkit:3.1.0

echo ""
echo "==> All containers installed. Verify with:"
echo "    trimmomatic --version"
echo "    salmon --version"
echo "    fasterq-dump --version"
