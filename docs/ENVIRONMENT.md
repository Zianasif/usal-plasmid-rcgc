# Environment and how to run things

Rebuild from scratch: `bash scripts/setup_env.sh`. What follows is why it looks like it does.

## Machine

WSL2 (Ubuntu) on Windows, 12 cores, 7.6 GB RAM. Repo folder is OneDrive-synced, so all
bulk data and outputs live on the WSL filesystem at `/home/zian/usal-plasmids/`
(939 GB free). Do not move them into the repo.

## Activating

```bash
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
eval "$(/home/zian/opt/bin/micromamba shell hook -s bash)"
micromamba activate rhizosmash
```

`scripts/run_one.sh` calls `micromamba run -n rhizosmash` directly, so it works from any
shell without activating first.

## The environment

`python=3.10` plus `hmmer2 hmmer diamond=2.0.15 fasttree prodigal blast muscle glimmerhmm`
(the list rhizoSMASH's README specifies), then `pip install` from the Zenodo source.
`rhizosmash --version` prints `antiSMASH 0.3.1` — the fork keeps the upstream version
string, which is expected, not a wrong install.

## Databases: deliberately empty

`/home/zian/usal-plasmids/db` is empty and that is correct.

`download-rhizosmash-databases` **fails** on its first step: Pfam 35.0 from
`ftp.ebi.ac.uk` over HTTPS gives `URLError: [Errno 104] Connection reset by peer`.
The same URL fails under `curl` with SSL error 35 for HEAD and ranged requests, though a
plain GET returns 200 — so it is a transfer quirk on this network, not an EBI outage.

It does not matter. rCGC detection is done by `antismash.detection.hmm_detection`, which
uses the **347 HMM profiles bundled in the tarball**. Verified: a full run completes with
an empty database dir and reports regions normally. Pfam and TIGRFam are only needed by
the optional annotation modules (`full_hmmer`, `cluster_hmmer`, `tigrfam`,
`knownclusterblast`), none of which we use under `--minimal`.

If those modules are ever wanted, fetch Pfam 35.0 over **FTP** (the FTP protocol works
where HTTPS does not) and place it at `db/pfam/35.0/Pfam-A.hmm.gz`; the downloader
checksum-matches an existing file and skips re-downloading it.

## Running rhizoSMASH

```bash
scripts/run_one.sh /home/zian/usal-plasmids/raw/extracted/fasta_final_filtered/<ACC>.fasta
```

Per plasmid, the script runs:

```
rhizosmash <fasta> --genefinding-tool prodigal --databases <db> \
           --output-dir work/rhizo/<ACC> --minimal --skip-zip-file --cpus 1
```

Flag notes, all verified against the source:

- `--genefinding-tool prodigal` — gene calling straight from FASTA. The flag name is
  built from the module prefix plus option name, so it does not appear as a literal
  string in the source. Choices: `glimmerhmm`, `prodigal`, `prodigal-m`, `none`, `error`.
  Default is `error`, so FASTA input **fails** without this flag. Calling genes here
  avoids Prokka's output-renaming problem Zaki flagged, and gives one consistent
  annotation across RefSeq plasmids and any metagenome plasmids added later.
- `--minimal` — detection only. This is what makes 9,183 runs tractable and what removes
  the Pfam dependency.
- `--taxon` — **do not pass it.** It has exactly one choice, `rhizo`, already the default.
- The output directory **must not exist or be empty**, or rhizoSMASH aborts with
  "Output directory contains other files, aborting for safety". This is why run logs go
  to `logs/runs/<ACC>.log` and not into the output dir, and why the script `rm -rf`s the
  target first. Getting this wrong was the one real bug in the first batch attempt.

Batch, 6 workers:

```bash
xargs -P 6 -n 1 scripts/run_one.sh < filelist.txt
```

`-P 6`, not 12: each worker holds HMM profiles in memory and 7.6 GB is the real limit.
The script skips any plasmid whose JSON already exists, so batches are restartable and
Ctrl-C is free.

## Measured performance

| workload | time |
|---|---|
| *P. putida* demo, 6.2 Mb, 6 cpus | 17 s |
| pSCAT (1.81 Mb plasmid), 1 cpu | 9.5 s |
| 32 plasmids / 23.2 Mb, `-P 6` | 38 s |
| 484 Rhizobiales / 242.3 Mb, `-P 6` | ~13 min, 0 failures |

Full 9,183 plasmids: roughly 1.5–3 h at `-P 6`, about 22 GB of output.

## Install validation

The bundled demo must report **exactly 26 regions** — the number rhizoSMASH's own README
documents. Confirmed two independent ways: 26 `areas` in the JSON and 26
`AP013070.1.region*.gbk` files. If a rebuild gives a different number, stop and
investigate before trusting any result.

## Reading the output

Per plasmid, `work/rhizo/<ACC>/<ACC>.json` holds `records[].areas[]`. Each area is one
rCGC region: `start`, `end`, `products` (the rule names that fired), and `protoclusters`
with `core_start`/`core_end`.

**`areas` are the regions**, matching the `region*.gbk` files one-to-one.

**Use core coordinates, not region spans, for any coverage metric.** Each rule adds 10 kb
of flanking neighbourhood, so region spans are inflated roughly 4x — measured across our
runs, only 24% of summed span is actual rule core. Zaki's own Figure 2 legend flags the
equivalent trap for BGC sizes.

Inside a region GBK, rhizoSMASH tags each CDS with `/gene_kind`. `catabolic` means a gene
the rule requires; its `/gene_functions` reads `catabolic (rule-based-clusters) RULE:
PROFILE`. `catabolic-additional` means a supporting gene; its `/gene_functions` names only
the profile. Untagged genes are flank padding. A gene can carry several `/gene_functions`
qualifiers, so parse them as a list (`scripts/kofam_prepare.py` does). Run 1 has 5,058
core, 8,012 additional and 23,891 flank genes across its 1,506 regions.

## Annotation phase: Bakta, KofamScan, MOB-suite

Environments: `bash scripts/setup_annotation_envs.sh`. Databases, separately and on a good
connection: `bash scripts/fetch_annotation_dbs.sh <bakta-full|bakta-light|kofam|mobsuite|all>`.
**One environment per tool**
(`bakta`, `kofamscan`, `mobsuite`), separate from `rhizosmash` and `bigscape`. The
validated rhizoSMASH env must never be touched, and MOB-suite pins old dependencies that
clash with the others.

**Memory is the constraint on this machine.** WSL sees 7.6 GB of the host's 15.7 GB, with
2 GB swap. Bakta's docs state no RAM figure, and its DIAMOND searches against the full
database are the likely peak. So peak RAM is measured on a real plasmid before choosing
the full DB and the degree of parallelism. If it does not fit, the options are to give WSL
more memory or to fall back to the light DB. To give WSL more memory, write
`C:\Users\ziana\.wslconfig` with `[wsl2]` / `memory=12GB` / `swap=16GB`, then run
`wsl --shutdown` from Windows. That restart kills every running WSL job, so do it between
batches.

### Bakta

Run per plasmid by `scripts/run_bakta.py` (restartable; `--jobs`, `--threads`,
`--limit`, `--only`). Never batch unrelated plasmids into one run: Pyrodigal trains on its
input. Per plasmid it passes:
- a replicon table (`<ACC> <ACC> p <c|l> <name>`), so the accession is the sequence ID and
  circular plasmids get origin-spanning genes;
- `--complete --keep-contig-headers --skip-plot`;
- `--translation-table 4` for Mycoplasmatales and Entomoplasmatales (13 *Mycoplasma* + 15
  *Spiroplasma* plasmids), 11 otherwise. *Phytoplasma* (Acholeplasmatales) uses 11;
- `--genus/--species/--plasmid` from File S1.

**Every output is checked**: one record, ID equal to the accession, length equal to File
S1. Only then is `work/bakta/<ACC>/.ok` written, and failures go to
`logs/bakta_failures.txt` with the reason.

### rhizoSMASH run 2

`scripts/run_rhizo_bakta_one.sh <ACC>`: the same rhizoSMASH and flags as run 1, but the
input is Bakta's `.gbff` and `--genefinding-tool none`, so Bakta's CDS calls are used
unchanged. `--output-basename <ACC>` keeps file names keyed by accession. It only runs
where Bakta's `.ok` exists. `scripts/compare_runs.py` then matches every rule hit
between the two runs (same rule, overlapping core).

### KofamScan

`scripts/kofam_prepare.py [run1|run2]` writes every protein in the rCGC regions to
`work/kofam/<run>/proteins.faa` (36,961 proteins for run 1). Each protein is tagged with
its rhizoSMASH role, rule and profile in `derived/rcgc_region_genes_<run>.csv`. KofamScan
then assigns KEGG orthologs using KOfam's per-KO adaptive thresholds.

### Network (2026-12-09)

The first install attempt stalled at ~60 KB/s (conda CDN), and Zenodo, KEGG and NCBI gave
2–12 KB/s. The same tests from Windows (`curl.exe`) gave the same speeds, so the
connection is at fault, not WSL networking (MTU was the usual suspect). That is why
`fetch_annotation_dbs.sh` resumes every transfer (`curl -C -`, abort-and-resume below
1 KB/s for 2 min) and checks md5 before unpacking. It is also why
`setup_annotation_envs.sh` treats an env as built only when its executable exists: the
interrupted install left an env folder holding only `conda-meta/`.

## Annotation as run: Prokka 1.14.6 (chosen 2026-12-09)

Bakta is deferred: see the network note above and `docs/PIPELINE.md`. Prokka 1.14.6 is
what the 2023 BGC run used, so rCGCs and BGCs then rest on the same gene calls.

**Env** `prokka`, its own env like every other tool:
```bash
export MAMBA_ROOT_PREFIX=/home/zian/micromamba
MAMBA_USE_SHARDED_REPODATA=false MAMBA_REMOTE_MAX_RETRIES=10 \
  micromamba create -y -n prokka --repodata-ttl 86400 -c conda-forge -c bioconda prokka=1.14.6
```
**What actually built it on 2026-12-09:** `bash scripts/install_env.sh prokka prokka=1.14.6`. It solves
with `--dry-run --json`, fetches the 290 package URLs with resumable, md5-checked curl
(8 in parallel, ~390 KB/s combined, 33 min), and then creates the env `--offline`. A plain
`micromamba create` kept stalling at 0 bytes/s on single downloads.

It resolves to prokka 1.14.6 (`pl5321hdfd78af_5`), perl-bioperl 1.7.8 and
**tbl2asn-forever 25.7.2f**. That last one is Bioconda's fix for the old tbl2asn refusing
to run past its expiry date. Total download is about 1 GB.
**`MAMBA_USE_SHARDED_REPODATA=false` matters on a slow link.** micromamba 2.10 fetches the
package index as many small "shards" by default. Each stalled shard request hangs with no
read timeout: two installs sat 10–20 min at 0 bytes/s. Flat repodata is one large file per
channel, and it gets through. **`--repodata-ttl 86400` matters too.** The channels send
`max-age=1200`, so a cached index is stale after 20 minutes. conda-forge's changes every few
minutes, so micromamba re-downloads all 480 MB of linux-64 index on every attempt and
never reaches the solve. Treating the cache as fresh for a day solved the environment in
30 s. Wrap the create in `timeout` and retry. Downloaded packages stay cached, so each
retry continues.

**Run** `python3 scripts/run_prokka.py --jobs J --cpus C [--only ACC,...]`. It is
restartable, runs largest first, and wraps each run in `/usr/bin/time -v`, so peak RAM is
in `logs/prokka_runs/<ACC>.log`. The naming fix:
- `--prefix <ACC>` and `--locustag <ACC without punctuation>` (unique across all 9,183,
  asserted at startup);
- no `--compliant`/`--centre`;
- organism fields from File S1.

Each `.gbk` is checked (one record, named by the accession, File S1 length, no "Genus
species" placeholder) before `.ok` is written. `--gcode 4` goes to Mycoplasmatales and
Entomoplasmatales, and `--kingdom Archaea` to the 169 archaeal plasmids.

**Check against 2023:** `python3 scripts/check_prokka_vs_2023.py` compares our CDS with
Zaki's inside his BGC regions. Region-file coordinates are local: `Orig. start` is
0-based, so absolute = local + Orig. start.

## Analysis phase as run, 2026-12-10

Everything after Prokka, in order. Paths are under `/home/zian/usal-plasmids` unless they
start with `scripts/` or `derived/`.

1. **Annotation and rhizoSMASH run 2:** `bash scripts/run_annotation_batch.sh`. Runs
   Prokka, then rhizoSMASH on Prokka's GenBank
   (`RHIZO_JOBS`, default jobs+1; keep ≤6 on 7.6 GB), then the 2023 gene-call check and
   `compare_runs.py`, then `kofam_prepare.py run2`. Log `logs/annotation_batch.log`.
   rhizoSMASH run 2 took 76 min at 6 parallel. The 15 plasmids with no Prokka CDS end
   in `logs/rhizo_prokka_failures.txt` as "all records skipped". That is expected,
   because there are no genes to scan.
2. **Q1–Q3 on a run:** `bash scripts/run_analyses.sh run1|run2|run2_nocontra|run2_anchor`
   (about 75 s each). Then `python3 scripts/compare_findings.py <dirA> <dirB> [labelA labelB]`.
   - `run1` writes to `derived/run1_rerun/` and must equal `derived/`.
   - The two `run2_*` variants need the keep lists from step 3.
3. **KofamScan:**
   - `bash scripts/run_kofamscan.sh run2 8`: 33 min. Writes
     `work/kofam/run2/kofam.detail.tsv`; log `logs/kofam_run2.log`.
   - Then `python3 scripts/kofam_support.py run2`, which scores against
     `derived/rule_expected_kos.csv` and writes the keep lists.
   - Rebuild the key with `python3 scripts/rule_expected_kos.py` after editing it.
4. **BiG-SCAPE on the run-2 subset:**
   ```bash
   cd scripts && USAL_RHIZO1=/home/zian/usal-plasmids/work/rhizo_prokka \
     USAL_BIGSCAPE=/home/zian/usal-plasmids/work/bigscape_subset_run2 \
     USAL_DERIVED=../derived/run2 python3 select_bigscape_subset.py
   BIGSCAPE_BASE=/home/zian/usal-plasmids/work/bigscape_subset_run2 BIGSCAPE_CORES=3 \
     bash scripts/run_bigscape_subset.sh
   ```
   It took 15 min on 3 cores.
   **Full set, core-trimmed** (the Q6 result, FINDINGS 9):
   ```bash
   W=/home/zian/usal-plasmids/work; P=/home/zian/micromamba/envs/bigscape/bin/python
   mkdir -p $W/bigscape_rcgc/input $W/bigscape_bgc/input
   cp $W/rhizo_prokka/*/*.region*.gbk $W/bigscape_rcgc/input/          # 1,507
   unzip -q -j /home/zian/usal-plasmids/raw/zenodo/BGCs_antismash.zip "BGCs/*.gbk" \
     -d $W/bigscape_bgc/input                                            # 1,560
   $P scripts/trim_regions_to_core.py $W/bigscape_rcgc/input $W/bigscape_rcgc_core/input
   $P scripts/trim_regions_to_core.py $W/bigscape_bgc/input  $W/bigscape_bgc_core/input
   for s in rcgc_core bgc_core; do
     BIGSCAPE_BASE=$W/bigscape_$s BIGSCAPE_CORES=6 setsid nohup \
       bash scripts/run_bigscape_subset.sh > /home/zian/usal-plasmids/logs/bigscape_$s.log 2>&1 &
   done                                                                  # 31 min each, together
   cd scripts && USAL_DERIVED=../derived/run2 python3 bigscape_families.py
   # KofamScan sensitivity, figures to a scratch folder:
   USAL_DERIVED=../derived/run2_nocontra USAL_RCGC_KEEP=../derived/rcgc_keep_nocontra.csv \
     USAL_FIGURES=/tmp/fig_nocontra python3 bigscape_families.py
   ```
   `bigscape_families.py` runs under the system python; it calls `bigscape_layout.py` in
   the bigscape env (networkx) for the network figure.
5. **MOB-suite:**
   - `python3 scripts/run_mobsuite_batches.py --jobs 4 --batch 100` runs `mob_typer --multi`
     in 92 batches of 100, dealt round-robin by size. That is about 6 min per batch with
     nothing else running, or about 10 min alongside Prokka. Log `logs/mobsuite_batch.txt`.
   - Then `python3 scripts/mobsuite_summary.py`, which writes
     `derived/mobsuite_typing.csv`. From then on, `run_analyses.sh` copies that table
     into each run folder. There it adds MOB cluster as the third clustering scheme in
     `order_models_clustered.py`, and runs `mobility_models.py` (Q5).
   - The 9,183 plasmids took 4 h 10 min (16:45 finish), all typed.

Long jobs were started with `setsid nohup … &` so they survive the terminal closing.

## epsSMASH (phase 2), 2026-12-11

The env is `epssmash` (`envs/epssmash.yml`, which also gives the two pip steps). It is
separate from `rhizosmash`: epsSMASH needs Python 3.11 and a development build of
antiSMASH (8.dev, commit c4c487f), and rhizoSMASH runs on antiSMASH 6.1.1.

Per plasmid: `scripts/run_epssmash_one.sh <ACC>`. It mirrors rhizoSMASH run 2:
- input: Prokka's GenBank, with `--genefinding-tool none`, so EPS clusters, rCGCs and the
  2023 BGCs sit on the same gene calls;
- `--minimal`: detection only, and it skips the ClusterBlast database check (the check
  fails without `--minimal`, because the database is not downloaded);
- `--hmmdetection-strictness loose`: the default, and the superset tier.

Flag differences from rhizoSMASH (antiSMASH 8):
- `--skip-zip-file` is gone; use `--no-zip-output`;
- otherwise the same flags, and the output directory must again be absent or empty.

**Install check.** *S. meliloti* pSymB (NC_003078.1) gives `succinoglycan` and
`galactoglucan` among its 6 regions, the two EPS clusters this plasmid is known for. In
the succinoglycan core, Prokka names exoK, exsH and galE. pSymA gives none.

**Batch:** `xargs -P 10 -n 1 scripts/run_epssmash_one.sh < work/epssmash_accessions.txt`.
- Each run takes about 190 MB, so 10 workers fit in 7.6 GB.
- Throughput is about 64 plasmids/min, mostly startup cost.
- Then `scripts/eps_collect.py` -> `derived/eps/`, and `scripts/eps_analysis.py`.
