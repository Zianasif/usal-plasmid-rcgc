#!/usr/bin/env bash
# Stages 1-2 end to end: Prokka on every plasmid, rhizoSMASH run 2 on its GenBank, then the
# checks. Restartable: every step skips plasmids already done, so just run it again.
#
#   nohup setsid bash scripts/run_annotation_batch.sh > /home/zian/usal-plasmids/logs/annotation_batch.log 2>&1 &
#
# Measured on the 5 test plasmids (2026-12-09): Prokka 7.5 s + 0.04 s/kb, ~190 MB RAM per
# job, so ~5-7 h for all 917 Mb at 5 jobs; rhizoSMASH run 2 ~3 s per plasmid, ~1.5 h.
# To stop: pkill -f run_annotation_batch.sh; pkill -f run_prokka.py  (then re-run to resume)
set -uo pipefail
REPO="/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis"
ROOT=/home/zian/usal-plasmids
JOBS=${JOBS:-5}
CPUS=${CPUS:-2}
RHIZO_JOBS=${RHIZO_JOBS:-$((JOBS + 1))}   # rhizoSMASH holds its HMMs in RAM: keep <= 6 on 7.6 GB
cd "$REPO"
stamp() { echo "[$(date '+%F %T')] $*"; }

stamp "1/4 Prokka: $JOBS jobs x $CPUS cpus"
nice -n 10 python3 scripts/run_prokka.py --jobs "$JOBS" --cpus "$CPUS" >> "$ROOT/logs/prokka_batch.txt" 2>&1   # append: a restart keeps the earlier log
stamp "    ok: $(find "$ROOT/work/prokka" -maxdepth 2 -name .ok | wc -l) / 9183;" \
      "failed: $(cut -f1 "$ROOT/logs/prokka_failures.txt" 2>/dev/null | sort -u | wc -l)"

stamp "2/4 rhizoSMASH run 2 on Prokka GenBank: $RHIZO_JOBS parallel"
ls "$ROOT/work/prokka" | nice -n 10 xargs -P "$RHIZO_JOBS" -n 1 scripts/run_rhizo_prokka_one.sh \
  > "$ROOT/logs/rhizo_prokka_batch.txt" 2>&1
stamp "    $(grep -c '^OK' "$ROOT/logs/rhizo_prokka_batch.txt") run," \
      "$(grep -c '^SKIP' "$ROOT/logs/rhizo_prokka_batch.txt") already done," \
      "$(grep -c '^FAIL' "$ROOT/logs/rhizo_prokka_batch.txt") failed"

stamp "3/4 gene calls vs 2023, and run 1 vs run 2"
python3 scripts/check_prokka_vs_2023.py > "$ROOT/logs/check_prokka_vs_2023.txt" 2>&1
tail -1 "$ROOT/logs/check_prokka_vs_2023.txt"
python3 scripts/compare_runs.py 2>&1 | tail -5

stamp "4/4 rCGC-region proteins for KofamScan"
python3 scripts/kofam_prepare.py run2 2>&1 | tail -4
stamp "done"
