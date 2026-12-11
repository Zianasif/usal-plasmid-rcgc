#!/usr/bin/env bash
# Run the Nextflow pipeline (main.nf) on this machine.
#
#   bash scripts/nf.sh                      everything, adopting what the stores already hold
#   bash scripts/nf.sh -profile test        5 plasmids annotated into a separate test store
#   bash scripts/nf.sh -resume              after an interruption (the stores make most of
#                                           this automatic anyway)
#   bash scripts/nf.sh --annotate false     run 1 and its analyses only
# Any Nextflow option or --param is passed through.
#
# Launched from /home/zian/usal-plasmids/nf, so Nextflow's cache (.nextflow/), its log and
# the task work dirs stay off OneDrive. Outputs: /home/zian/usal-plasmids/results.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DATA=/home/zian/usal-plasmids
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
export PATH="/home/zian/opt/bin:$MAMBA_ROOT_PREFIX/envs/nextflow/bin:$PATH"
export NXF_WORK="$DATA/nf/work"
export NXF_OPTS="${NXF_OPTS:--Xms256m -Xmx2g}"

command -v nextflow >/dev/null || { echo "no nextflow: bash scripts/install_env.sh nextflow nextflow=26.10.7"; exit 1; }
command -v micromamba >/dev/null || { echo "no micromamba at /home/zian/opt/bin"; exit 1; }

# The earlier batch scripts write into the same stores (work/prokka, work/rhizo_prokka).
# Two writers on one folder corrupt it, so wait for them unless this is the test profile,
# which annotates into its own store.
if [[ " $* " != *" -profile test "* ]] && pgrep -f -E "run_annotation_batch.sh|run_prokka.py|run_rhizo_prokka_one.sh" >/dev/null; then
    echo "The batch annotation (scripts/run_annotation_batch.sh) is still running and writes into"
    echo "the same stores. Wait for it, or stop it: pkill -f run_annotation_batch.sh; pkill -f run_prokka.py"
    echo "(-profile test is safe meanwhile.)"
    exit 1
fi

mkdir -p "$DATA/nf"
cd "$DATA/nf"
exec nextflow run "$REPO/main.nf" -ansi-log false "$@"
