#!/usr/bin/env bash
# Fetch the KOfam and MOB-suite databases. Build the envs first (envs/kofamscan.yml,
# envs/mobsuite.yml; docs/ENVIRONMENT.md), then run this on a good connection.
# usage: fetch_annotation_dbs.sh [kofam|mobsuite|all]   (default all)
#
# Every download is RESUMABLE (curl -C -) and VERIFIED against the publisher's md5 before
# anything is unpacked: on 2026-12-09 this network ran at 2-60 KB/s with stalls, and a
# large download that restarts from zero on every drop never finishes.
#
#   KOfam profiles + ko_list from KEGG (genome.jp); no md5 published, gzip -t instead.
#   MOB-suite DB via mob_init.
set -uo pipefail
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
MM=/home/zian/opt/bin/micromamba
DB=/home/zian/usal-plasmids/db
LOG=/home/zian/usal-plasmids/logs
WHAT=${1:-all}
mkdir -p "$DB" "$LOG"
step() { echo "[$(date +%F_%T)] $*"; }

fetch() {   # url, output file, expected md5 (or "-" = no md5 published; gzip -t if .gz)
  local url=$1 out=$2 md5=$3
  if [[ "$md5" != "-" && -s "$out" ]] && echo "$md5  $out" | md5sum -c --quiet 2>/dev/null; then
    step "$out already complete"; return 0
  fi
  # without an md5, a complete file must be recognised some other way, or curl -C -
  # asks for a byte range past its end, gets HTTP 416, and the retry loop never ends
  if [[ "$md5" == "-" && -s "$out" ]]; then
    if [[ "$out" != *.gz ]] || gzip -t "$out" 2>/dev/null; then
      step "$out already complete (no md5 published; gzip -t ok)"; return 0
    fi
  fi
  step "downloading $out (resumable)"
  local i
  for i in $(seq 1 50); do        # resume across drops; each pass continues the file
    curl -L --fail -C - --retry 5 --retry-delay 10 --speed-limit 1000 --speed-time 120 \
      -o "$out" "$url" && break
    step "  transfer interrupted (pass $i), resuming in 30 s"; sleep 30
  done
  if [[ "$md5" != "-" ]]; then
    echo "$md5  $out" | md5sum -c || { step "FAIL md5 $out"; return 1; }
  fi
}

kofam() {
  mkdir -p "$DB/kofam" && cd "$DB/kofam" || return 1
  [[ -s ko_list && -d profiles ]] && { step "KOfam already unpacked"; return 0; }
  curl -sL --max-time 120 https://www.genome.jp/ftp/db/kofam/ > release_listing.html || true
  for f in ko_list.gz profiles.tar.gz README; do
    fetch "https://www.genome.jp/ftp/db/kofam/$f" "$f" - || return 1
  done
  gzip -t ko_list.gz && gzip -t profiles.tar.gz || { step "FAIL KOfam archive corrupt"; return 1; }
  gunzip -kf ko_list.gz && tar xzf profiles.tar.gz
  step "KOfam ready: $(ls profiles/*.hmm | wc -l) profiles, $(($(wc -l < ko_list) - 1)) KOs"
}

mobsuite() {
  mkdir -p "$DB/mobsuite"
  step "mob_init -> $DB/mobsuite"
  "$MM" run -n mobsuite mob_init -d "$DB/mobsuite" && step "MOB-suite DB ready" \
    || { step "FAIL mob_init"; return 1; }
}

rc=0
case $WHAT in
  kofam)       kofam          || rc=1 ;;
  mobsuite)    mobsuite       || rc=1 ;;
  all)         kofam || rc=1; mobsuite || rc=1 ;;
  *) echo "unknown target $WHAT"; exit 2 ;;
esac
step "fetch_annotation_dbs $WHAT finished, exit $rc"
exit $rc
