#!/usr/bin/env bash
# Rebuild the rhizoSMASH environment from scratch.
# These are the exact steps that worked on 2026-12-04 (WSL2, Ubuntu, 12 cores, 7.6 GB RAM).
#
# NOTE ON DATABASES: do NOT run download-rhizosmash-databases. It fails on the Pfam step
# ("Connection reset by peer" from ftp.ebi.ac.uk) and is not needed: the rCGC detection
# module uses the 347 HMM profiles bundled in the source tarball. Only the optional
# annotation modules (full_hmmer, cluster_hmmer, tigrfam, knownclusterblast) need Pfam.
set -euo pipefail

PREFIX=/home/zian/micromamba
MM=/home/zian/opt/bin/micromamba
SRC=/home/zian/usal-plasmids/raw/rhizosmash_src/rhizosmash-rhizo-0.3.1

# --- 1. micromamba (static binary, no root needed) -------------------------
if [[ ! -x "$MM" ]]; then
  mkdir -p /home/zian/opt && cd /home/zian/opt
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba
fi

# --- 2. rhizoSMASH source from Zenodo (record 16780331, AGPL-3.0) ---------
# The upstream GitLab repo (git.wur.nl/yuze.li/rhizosmash) is PRIVATE - 401 on the git
# endpoint, 404 on the API. The Zenodo tarball is the complete release and is what we use.
if [[ ! -d "$SRC" ]]; then
  mkdir -p "$(dirname "$SRC")" && cd "$(dirname "$SRC")"
  curl -L --fail -o rhizosmash-rhizo-0.3.1.tar.gz \
    "https://zenodo.org/records/16780331/files/rhizosmash-rhizo-0.3.1.tar.gz?download=1"
  tar xzf rhizosmash-rhizo-0.3.1.tar.gz
fi

# --- 3. environment: python 3.10 + the binary deps the README lists -------
export MAMBA_ROOT_PREFIX="$PREFIX"
"$MM" create -y -n rhizosmash -c conda-forge -c bioconda \
  python=3.10 hmmer2 hmmer "diamond=2.0.15" fasttree prodigal blast muscle glimmerhmm

# --- 4. install rhizoSMASH ------------------------------------------------
"$MM" run -n rhizosmash pip install "$SRC"

# --- 5. verify: the demo must report exactly 26 regions -------------------
"$MM" run -n rhizosmash rhizosmash --version      # prints "antiSMASH 0.3.1" (fork keeps upstream string)
"$MM" run -n rhizosmash rhizosmash "$SRC/test.gbff.gz" \
  --output-dir /tmp/rhizosmash_demo --minimal --skip-zip-file --cpus 6
echo -n "demo regions (expect 26): "
ls /tmp/rhizosmash_demo/*.region*.gbk | wc -l
