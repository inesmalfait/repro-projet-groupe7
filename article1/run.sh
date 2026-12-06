#!/usr/bin/env bash
set -euo pipefail

# Execute the Project 1 Snakemake pipeline from the article1/ directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

# Default to 4 CPU cores unless passed as the first argument (e.g., ./run.sh 8)
CORES="${1:-4}"

echo "Running Project 1 (S. aureus persisters RNA-Seq) with ${CORES} cores..."
snakemake -s Snakefile --cores "${CORES}" --use-apptainer "$@"