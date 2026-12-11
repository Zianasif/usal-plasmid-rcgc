#!/bin/bash
set -euo pipefail
MM=/home/zian/opt/bin/micromamba
# BiG-SCAPE 1.1.8 on one folder of region GBKs (stage 5, FINDINGS 9).
# usage: BIGSCAPE_BASE=/home/zian/usal-plasmids/work/bigscape_rcgc_core bash scripts/run_bigscape.sh
#        (reads $BIGSCAPE_BASE/input/*.gbk, writes $BIGSCAPE_BASE/output; docs/ENVIRONMENT.md)
BASE=${BIGSCAPE_BASE:?set BIGSCAPE_BASE to a folder holding input/*.gbk}
PFAM=/home/zian/usal-plasmids/db/pfam
IN=$BASE/input
OUT=$BASE/output

# Pfam-A index. hmmpress writes .h3i LAST and leaves it 0 bytes until it finishes, so a
# mere existence check can pass on a half-built index: build it unless all four files are
# non-empty, then confirm hmmscan will actually open the database.
need=0
for ext in h3f h3i h3m h3p; do [ -s "$PFAM/Pfam-A.hmm.$ext" ] || need=1; done
if [ "$need" = 1 ]; then
  [ -s "$PFAM/Pfam-A.hmm" ] || gunzip -kf "$PFAM/Pfam-A.hmm.gz"
  rm -f "$PFAM"/Pfam-A.hmm.h3?
  $MM run -n bigscape hmmpress "$PFAM/Pfam-A.hmm"
fi
$MM run -n bigscape hmmscan -h >/dev/null 2>&1 || { echo "FAIL: hmmscan not callable"; exit 1; }
echo "Pfam index present: $(grep -c '^NAME' "$PFAM/Pfam-A.hmm") models"
echo "input GBKs: $(ls "$IN" | wc -l)"
rm -rf "$OUT"; mkdir -p "$OUT"

# Matching Zaki's 2023 invocation where it matters (--mode auto, --mix, default
# c0.30) but WITHOUT --mibig: MIBiG is a biosynthetic reference set and offers
# catabolic clusters nothing to match. Extra cutoffs show whether families form
# at all at looser thresholds. --include_singletons so unlinked clusters are
# counted rather than silently dropped from the network files.
time $MM run -n bigscape bigscape \
  -i "$IN" -o "$OUT" \
  --pfam_dir "$PFAM" \
  --cores "${BIGSCAPE_CORES:-6}" \
  --mode auto \
  --mix \
  --include_singletons \
  --cutoffs 0.30 0.50 0.70 \
  --clans-off \
  --verbose
echo "=== exit ok"
