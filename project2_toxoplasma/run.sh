
#!/usr/bin/env bash
set -euo pipefail

# Execute the Project 2 Snakemake pipeline from the project directory
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

# Default to 4 CPU cores unless passed as the first argument
CORES="${1:-4}"

echo "Running Project 2 (Toxoplasma gondii RNA-Seq) with ${CORES} cores..."

snakemake -s Snakefile --cores "${CORES}" --use-apptainer "${@:2}"
