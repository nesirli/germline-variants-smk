#!/bin/bash
#SBATCH --job-name=germline
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=4-00:00:00
#SBATCH --output=slurm-%x-%j.out
##SBATCH --partition=compute
##SBATCH --account=nesirli

# Runs the whole pipeline inside this one job, on one node.
#
# Usage:   sbatch run_pipeline.slurm <ci|giab|patient|all> [extra snakemake args]
# Example: sbatch run_pipeline.slurm all             # downloads, then giab, then patient
#          sbatch run_pipeline.slurm giab
#          sbatch run_pipeline.slurm giab benchmark      # only one target
#
# If compute nodes have no internet, first run `pixi run resources` on a login or
# transfer node. Re-submitting resumes where the last job stopped.

set -euo pipefail

PROFILE=${1:-giab}
shift || true

case "$PROFILE" in
    ci | giab | patient | all) ;;
    *)
        echo "Unknown profile '$PROFILE'. Use ci, giab, patient or all." >&2
        exit 1
        ;;
esac

cd "${SLURM_SUBMIT_DIR:-$(pwd)}"
export PATH="$HOME/.pixi/bin:$PATH"

if ! command -v pixi >/dev/null; then
    echo "pixi not found. Install it with: curl -fsSL https://pixi.sh/install.sh | bash" >&2
    exit 1
fi

echo "profile=$PROFILE cpus=${SLURM_CPUS_PER_TASK:-?} node=$(hostname) start=$(date)"

if [ "$PROFILE" = all ]; then
    ./run_all.sh
else
    pixi install --all --locked
    pixi run snakemake "$@" \
        --profile "profiles/$PROFILE" \
        --cores "${SLURM_CPUS_PER_TASK:-1}" \
        --resources mem_mb="${SLURM_MEM_PER_NODE:-16000}"
fi

echo "done=$(date) elapsed=$((SECONDS / 3600))h$((SECONDS % 3600 / 60))m$((SECONDS % 60))s"
