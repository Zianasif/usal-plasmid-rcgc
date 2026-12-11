#!/usr/bin/env bash
# KofamScan 1.3.0 on the proteins of every rCGC region of one rhizoSMASH run (stage 3).
# usage: run_kofamscan.sh [run2|run1] [cpus]        default run2, 8 cpus
#
# Input  work/kofam/<run>/proteins.faa        (scripts/kofam_prepare.py <run>)
# Output work/kofam/<run>/kofam.detail.tsv    every hit, '*' = above the KO's adaptive
#                                             threshold (what kofam_support.py counts)
# Then:  python3 scripts/kofam_support.py <run>
# KOfam database from scripts/fetch_annotation_dbs.sh kofam: db/kofam/{profiles,ko_list}.
# The prokaryote.hal list restricts the search to prokaryotic KO profiles, as KOfam
# recommends for bacterial/archaeal proteins.
set -euo pipefail
RUN=${1:-run2}
CPUS=${2:-8}
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
MM=/home/zian/opt/bin/micromamba
DB=/home/zian/usal-plasmids/db/kofam
W=/home/zian/usal-plasmids/work/kofam/$RUN
[[ -s $W/proteins.faa ]] || { echo "no $W/proteins.faa: run scripts/kofam_prepare.py $RUN"; exit 1; }
[[ -s $DB/ko_list && -s $DB/profiles/prokaryote.hal ]] || { echo "KOfam DB incomplete in $DB"; exit 1; }
echo "[$(date +%T)] KofamScan $RUN: $(grep -c '>' "$W/proteins.faa") proteins, $CPUS cpus"
rm -rf "$W/tmp"
"$MM" run -n kofamscan exec_annotation -p "$DB/profiles/prokaryote.hal" -k "$DB/ko_list" \
    --cpu "$CPUS" --tmp-dir "$W/tmp" -f detail-tsv -o "$W/kofam.detail.tsv.part" "$W/proteins.faa"
mv "$W/kofam.detail.tsv.part" "$W/kofam.detail.tsv"
rm -rf "$W/tmp"
echo "[$(date +%T)] wrote $W/kofam.detail.tsv: $(grep -c '^\*' "$W/kofam.detail.tsv") hits above threshold"
