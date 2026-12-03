#!/bin/bash
# Download every input, then run the giab and patient profiles back to back.
# Works on any Linux/macOS machine, or inside a SLURM job (sbatch run_pipeline.slurm all).
# On a remote machine, run it inside tmux so it survives a dropped SSH session:
#   tmux new -s run './run_all.sh 2>&1 | tee run_all.log'
#
# CORES and MEM_MB default to the SLURM allocation, or to the whole machine.

set -euo pipefail
cd "$(dirname "$0")"

detect_mem_mb() {
    if [ -n "${SLURM_MEM_PER_NODE:-}" ]; then
        echo "$SLURM_MEM_PER_NODE"
    elif [ -r /proc/meminfo ]; then
        awk '/MemAvailable/ {print int($2 / 1024 * 0.9)}' /proc/meminfo
    else
        echo $(($(sysctl -n hw.memsize) / 1048576 * 9 / 10))
    fi
}

CORES=${CORES:-${SLURM_CPUS_PER_TASK:-$(getconf _NPROCESSORS_ONLN)}}
MEM_MB=${MEM_MB:-$(detect_mem_mb)}

stage() {
    local name=$1 profile=$2
    shift 2
    local start=$SECONDS
    echo "== $name: start $(date) (cores=$CORES mem_mb=$MEM_MB)"
    pixi run snakemake "$@" \
        --profile "profiles/$profile" \
        --cores "$CORES" \
        --resources mem_mb="$MEM_MB"
    echo "== $name: done $(date), took $(((SECONDS - start) / 60)) min"
}

pixi install --all --locked

# All downloads run in parallel with the bwa-mem2 index build.
stage resources giab resources --config samplesheet=config/samples.all.tsv
stage giab giab
stage patient patient

echo "== all done, total $((SECONDS / 3600))h$((SECONDS % 3600 / 60))m"
