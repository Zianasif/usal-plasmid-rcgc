#!/usr/bin/env bash
# One plasmid through one detector. Restartable: a plasmid whose JSON exists is skipped.
#
#   run_smash_one.sh run1 <ACC|path.fasta>  rhizoSMASH 0.3.1 on the FASTA, Prodigal genes
#                                            -> work/rhizo/<ACC>           (stage 1, run 1)
#   run_smash_one.sh run2 <ACC>             rhizoSMASH 0.3.1 on Prokka's GenBank
#                                            -> work/rhizo_prokka/<ACC>    (stage 2, primary)
#   run_smash_one.sh eps  <ACC>             epsSMASH 2.0.0beta on Prokka's GenBank
#                                            -> work/epssmash/<ACC>        (stage 7, Q7)
#   batch:  xargs -P 6 -n 1 scripts/run_smash_one.sh run2 < accessions.txt
#
# run2 and eps take Prokka's GenBank with --genefinding-tool none, so rCGCs, EPS clusters
# and the 2023 BGCs all sit on the same gene calls (Prokka 1.14.6, as Zaki's antiSMASH run).
# They only run where Prokka's output passed its checks (work/prokka/<ACC>/.ok).
# eps: --minimal = detection only (no Pfam/ClusterBlast annotation, which need the big
# databases). Strictness "loose" is the superset tier: every hit is later labelled
# strict / relaxed / loose from its rule's file, and no strict rule has a looser superior,
# so the strict-tier calls equal a --hmmdetection-strictness strict run.
#
# Each command is exactly the one the batch runs used (run 1 2026-12-04, run 2 2026-12-09,
# eps 2026-12-11; until 2026-12-11 three scripts: run_one.sh, run_rhizo_prokka_one.sh,
# run_epssmash_one.sh). Nextflow (modules/rhizosmash.nf) runs the same rhizoSMASH commands.
# USAL_SMASH_OUT / USAL_SMASH_LOGS redirect outputs and logs (for tests); inputs stay put.
set -uo pipefail
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
MM=/home/zian/opt/bin/micromamba
ROOT=/home/zian/usal-plasmids
WORK=${USAL_SMASH_OUT:-$ROOT/work}
LOGS=${USAL_SMASH_LOGS:-$ROOT/logs}
DB=$ROOT/db
USAGE="usage: run_smash_one.sh run1|run2|eps <ACC>"
MODE=${1:?$USAGE}
ARG=${2:?$USAGE}
ACC=$(basename "$ARG" .fasta)
GBK=$ROOT/work/prokka/$ACC/$ACC.gbk

case $MODE in
  run1)
    FA=$ARG; [[ -f $FA ]] || FA=$ROOT/raw/extracted/fasta_final_filtered/$ACC.fasta
    OUT=$WORK/rhizo/$ACC; LOGD=$LOGS/runs; FAIL=$LOGS/rhizo_failures.txt
    CMD=(-n rhizosmash rhizosmash "$FA"
         --genefinding-tool prodigal --databases "$DB"
         --output-dir "$OUT" --minimal --skip-zip-file --cpus 1) ;;
  run2)
    OUT=$WORK/rhizo_prokka/$ACC; LOGD=$LOGS/rhizo_prokka_runs; FAIL=$LOGS/rhizo_prokka_failures.txt
    CMD=(-n rhizosmash rhizosmash "$GBK"
         --genefinding-tool none --databases "$DB"
         --output-dir "$OUT" --output-basename "$ACC" --minimal --skip-zip-file --cpus 1) ;;
  eps)
    OUT=$WORK/epssmash/$ACC; LOGD=$LOGS/epssmash_runs; FAIL=$LOGS/epssmash_failures.txt
    CMD=(-n epssmash epsSMASH "$GBK"
         --genefinding-tool none --hmmdetection-strictness loose
         --output-dir "$OUT" --output-basename "$ACC" --minimal --no-zip-output --cpus 1) ;;
  *) echo "$USAGE" >&2; exit 2 ;;
esac

mkdir -p "$LOGD" "$(dirname "$OUT")"
if [[ $MODE != run1 && ! -f $ROOT/work/prokka/$ACC/.ok ]]; then echo "NOPROKKA $ACC"; exit 0; fi
[[ -s "$OUT/$ACC.json" ]] && { echo "SKIP $ACC"; exit 0; }
rm -rf "$OUT"                      # must be absent/empty or the antiSMASH-family tools abort
if "$MM" run "${CMD[@]}" > "$LOGD/$ACC.log" 2>&1; then
  echo "OK   $ACC"
else
  echo "FAIL $ACC" | tee -a "$FAIL"
fi
