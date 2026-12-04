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
