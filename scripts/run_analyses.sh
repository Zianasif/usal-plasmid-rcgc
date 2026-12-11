#!/usr/bin/env bash
# Re-run the Q1-Q3 analyses (FINDINGS sections 1-6) on one rhizoSMASH run, unchanged code.
#
#   bash scripts/run_analyses.sh run2      Prokka gene calls -> derived/run2/
#   bash scripts/run_analyses.sh run1      Prodigal (the original)  -> derived/run1_rerun/
#   bash scripts/run_analyses.sh run2_nocontra | run2_anchor
#        run 2 counting only the rCGCs KOfam does not contradict | that carry the anchor KO
#        (keep lists from scripts/kofam_support.py run2)
#
# The scripts read only plasmid_master_table_ptu.csv and the rhizoSMASH folder, and chain
# everything else through USAL_DERIVED. So pointing USAL_RHIZO1 at another run's folder and
# USAL_DERIVED at an empty one reproduces every table for that run without touching
# derived/ itself, which stays the run-1 record the FINDINGS were written from.
# run1 into a separate folder is the control: its tables must equal derived/'s.
# The printed reports go to <folder>/reports/, one per script.
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RUN=${1:?usage: run_analyses.sh run1|run2|run2_nocontra|run2_anchor}
case $RUN in
  run1) SRC=/home/zian/usal-plasmids/work/rhizo;         OUT="$REPO/derived/run1_rerun" ;;
  run2) SRC=/home/zian/usal-plasmids/work/rhizo_prokka;  OUT="$REPO/derived/run2" ;;
  run2_nocontra|run2_anchor)   # KOfam sensitivity: run 2 minus the rCGCs KOfam rejects
        SRC=/home/zian/usal-plasmids/work/rhizo_prokka;  OUT="$REPO/derived/$RUN"
        KEEP="$REPO/derived/rcgc_keep_${RUN#run2_}.csv"
        [[ -s $KEEP ]] || { echo "no $KEEP: run scripts/kofam_support.py run2"; exit 1; }
        export USAL_RCGC_KEEP="$KEEP" ;;
  *) echo "unknown run $RUN"; exit 2 ;;
esac
mkdir -p "$OUT/reports"
cp "$REPO/derived/plasmid_master_table_ptu.csv" "$OUT/"
# MOB-suite typing, once it exists, adds MOB cluster as the third clustering scheme
[[ -s $REPO/derived/mobsuite_typing.csv ]] && cp "$REPO/derived/mobsuite_typing.csv" "$OUT/"
export USAL_DERIVED="$OUT" USAL_RHIZO1="$SRC" PYTHONDONTWRITEBYTECODE=1
cd "$REPO/scripts"
STEPS="analyse analyse2 analyse3 analyse4 order_models_clustered substrate_profiles"
[[ -s $OUT/mobsuite_typing.csv ]] && STEPS="$STEPS mobility_models"
for s in $STEPS; do
  echo "[$(date +%T)] $RUN: $s"
  python3 "$s.py" > "$OUT/reports/$s.txt" 2>&1 || { echo "  FAILED, see $OUT/reports/$s.txt"; exit 1; }
done
echo "[$(date +%T)] $RUN done: tables in $OUT, reports in $OUT/reports"
