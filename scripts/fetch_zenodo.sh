#!/usr/bin/env bash
set -uo pipefail
DEST=/home/zian/usal-plasmids/raw/zenodo
cd "$DEST" || exit 1

# filename:md5 from the Zenodo API for record 7816421
declare -A SUMS=(
  ["plasmid_fasta_final_filtered.zip"]="e129115952c84b8a368857f954441791"
  ["BGCs_antismash.zip"]="d1d6424eb6396958cafa3c35c92df0c5"
  ["bigscape_output.zip"]="07ab5fc6a2f6041438e83885edce66cc"
)

for f in "${!SUMS[@]}"; do
  url="https://zenodo.org/records/7816421/files/${f}?download=1"
  echo "=== $f ==="
  curl -L --fail --retry 5 --retry-delay 5 -C - -o "$f" "$url" || { echo "FAILED: $f"; continue; }
  got=$(md5sum "$f" | cut -d' ' -f1)
  if [[ "$got" == "${SUMS[$f]}" ]]; then echo "md5 OK  $f"; else echo "md5 MISMATCH $f got=$got want=${SUMS[$f]}"; fi
done
echo "=== done ==="
ls -lh "$DEST"
