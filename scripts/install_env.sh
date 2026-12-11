#!/usr/bin/env bash
# Build a micromamba env on a slow, stalling connection.
#
#   bash scripts/install_env.sh <name> <spec> [<spec> ...]
#   bash scripts/install_env.sh prokka prokka=1.14.6
#   bash scripts/install_env.sh nextflow nextflow=26.10.7
#
# What worked on 2026-12-09 (2-400 KB/s, frequent stalls), where a plain
# `micromamba create` sat at 0 bytes/s for 20+ minutes:
#   1. solve only (--dry-run --json) from flat, day-cached repodata
#   2. fetch every package URL with resumable curl, 8 in parallel, size+md5 checked
#   3. hard-link the tarballs into pkgs/ and create the env --offline
# prokka env: prokka 1.14.6 (pl5321hdfd78af_5), tbl2asn-forever 25.7.2f, 290 packages, 1.28 GB.
# The solved plan and the URL/md5 list stay in logs/env_build/<name>/ as the env's record.
set -euo pipefail
[ $# -ge 2 ] || { echo "usage: $0 <env name> <spec> [<spec> ...]"; exit 2; }
NAME=$1; shift
export MAMBA_ROOT_PREFIX=/home/zian/micromamba MAMBA_USE_SHARDED_REPODATA=false
MM=/home/zian/opt/bin/micromamba
SPEC=(-c conda-forge -c bioconda "$@")
WORK=/home/zian/usal-plasmids/logs/env_build/$NAME
mkdir -p "$WORK"; cd "$WORK"

# 1. solve
timeout 30m "$MM" create -y -n "$NAME" --repodata-ttl 86400 --dry-run --json "${SPEC[@]}" > plan.json
python3 - <<'EOF'
import json
link = json.load(open("plan.json"))["actions"]["LINK"]
with open("fetch.tsv", "w") as fh:
    for p in link:
        path = "/home/zian/micromamba/pkgs/https/" + p["url"].split("https://", 1)[1]
        fh.write("\t".join([p["url"], path, str(p["size"]), p.get("md5", "")]) + "\n")
print(len(link), "packages, %.0f MB" % (sum(p["size"] for p in link) / 1e6))
EOF

# 2. fetch (restartable: a complete, md5-good file is left alone)
fetch_one() {
  IFS=$'\t' read -r url path size md5 <<< "$1"
  mkdir -p "$(dirname "$path")"
  for _ in $(seq 1 40); do
    have=$(stat -c%s "$path" 2>/dev/null || echo 0)
    [ "$have" -gt "$size" ] && { rm -f "$path"; have=0; }
    [ "$have" -eq "$size" ] && break
    curl -sL --fail -C - --retry 5 --retry-delay 5 --speed-limit 2000 --speed-time 60 \
         -o "$path" "$url" || sleep 5
  done
  [ "$(stat -c%s "$path" 2>/dev/null || echo 0)" -eq "$size" ] || { echo "SIZEFAIL $path"; return 1; }
  if [ -n "$md5" ] && [ "$(md5sum "$path" | cut -d' ' -f1)" != "$md5" ]; then
    echo "MD5FAIL $path"; rm -f "$path"; return 1
  fi
  echo "OK $(basename "$path")"
}
export -f fetch_one
tr '\n' '\0' < fetch.tsv | xargs -0 -P 8 -I{} bash -c 'fetch_one "$1"' _ {} > fetch_results.txt || true
nbad=$(grep -vc '^OK' fetch_results.txt || true)
[ "$nbad" -eq 0 ] || { echo "$nbad packages failed; re-run this script"; grep -v '^OK' fetch_results.txt; exit 1; }

# 3. link into the package cache and create offline
cut -f2 fetch.tsv | while read -r p; do ln -f "$p" "$MAMBA_ROOT_PREFIX/pkgs/$(basename "$p")"; done
rm -rf "$MAMBA_ROOT_PREFIX/envs/$NAME"
"$MM" create -y -n "$NAME" --offline --repodata-ttl 86400 "${SPEC[@]}"
echo "env $NAME built: $MAMBA_ROOT_PREFIX/envs/$NAME"
