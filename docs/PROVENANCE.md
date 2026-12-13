# Data provenance

Every input, where it came from, and its checksum. Verified 2026-12-04.

Bulk data is **not** in this repo (the folder is OneDrive-synced). It lives under
`/home/zian/usal-plasmids/`. `scripts/fetch_zenodo.sh` re-downloads and re-verifies it.

## Layout outside the repo

```
/home/zian/usal-plasmids/
  raw/zenodo/              the three Zenodo archives
  raw/extracted/           9,183 plasmid FASTAs
  raw/rhizosmash_src/      rhizoSMASH 0.3.1 source
  raw/redondo_salvo/       PTU supplementary (copies also in data/external/)
  work/rhizo/<ACC>/        rhizoSMASH run 1: Prodigal gene calls from FASTA (2026-12-04)
  work/prokka/<ACC>/       Prokka 1.14.6 annotation, one dir per plasmid (from 2026-12-09)
  work/rhizo_prokka/<ACC>/ rhizoSMASH run 2: on Prokka's gene calls
  (work/bakta/, work/rhizo_bakta/: Bakta route, deferred, not created)
  work/kofam/              KofamScan on the proteins of rCGC regions
  work/mobsuite/<ACC>/     MOB-suite mob_typer, one dir per plasmid
  work/bigscape_subset/    BiG-SCAPE feasibility test (104 rCGC GBKs)
  logs/, logs/runs/        batch logs, one run log per plasmid
  logs/prokka_runs/        Prokka log per plasmid, with /usr/bin/time -v (peak RAM, wall time)
  logs/env_build/prokka/   the env's solved plan (plan.json) and package URL/md5 list
  db/                      rhizoSMASH db dir (empty by design, see docs/ENVIRONMENT.md)
  db/pfam/                 Pfam-A current release, hmmpressed, for BiG-SCAPE
  db/bakta/                Bakta DB (deferred, not downloaded)
  db/kofam/                KOfam profiles + ko_list
  db/mobsuite/             MOB-suite reference DB
/home/zian/micromamba/envs/   rhizosmash, bigscape, prokka (built 2026-12-09); kofamscan, mobsuite to come
```

## 1. Plasmid sequences and the 2023 BGC calls

Zenodo record **7816421**, "Global map of specialized metabolites encoded in prokaryotic
plasmids", published 2023-03-15. Supporting data for Saati-Santamaría 2023 (see below).

| file | size | md5 |
|---|---|---|
| `plasmid_fasta_final_filtered.zip` | 283.2 MB | `e129115952c84b8a368857f954441791` |
| `BGCs_antismash.zip` | 44.6 MB | `d1d6424eb6396958cafa3c35c92df0c5` |
| `bigscape_output.zip` | 150.5 MB | `07ab5fc6a2f6041438e83885edce66cc` |

All three md5s match the values the Zenodo API reports.

**Integrity check on the sequences** (`scripts/verify_fasta.py`): 9,183 FASTA files,
exactly one record each, and **every sequence length matches File S1 exactly** (zero
mismatches). 917.4 Mb total. Accession sets are identical in both directions.

`BGCs_antismash.zip` holds the antiSMASH 6.1.1 calls from the 2023 paper. It is the
**negative control** for this project — see `docs/FINDINGS.md`.

**The region files carry no accession, and the mapping is recovered (2026-12-09).** The
2023 pipeline ran Prokka 1.14.6 before antiSMASH. Prokka renamed every record to
`<TAG>_1`, where TAG is an 8-letter locus-tag prefix, and wrote "Genus species strain
strain." as the definition. So `BGCs/OOHEMKKK_1.region001.gbk` names no plasmid; this is
the renaming problem Zaki flagged. TAG is not random, though. With no `--locustag`, Prokka
derives it from the input file: the MD5 of the FASTA file's bytes, as uppercase hex, with
digits 0–9 mapped to the letters G–P, first 8 characters.
`scripts/recover_bgc_accessions.py` recomputes it for all 9,183 FASTAs. Results:
- **All 1,029 tags recovered**, with no two FASTAs sharing a tag.
- Every plasmid's region-file count equals its `n_bgc` in File S1.
- All 1,560 regions fall inside their plasmid.

Output: `derived/bgc_regions_2023.csv`, one row per BGC region with accession,
coordinates and products. **The match also proves our 9,183 FASTAs are byte-identical to
the files Prokka read in 2023**, which is a stronger check than the length comparison
above.

For Zaki, `scripts/make_naming_kit.py` (2026-12-13) packages this as `share/prokka_naming/`.
It contains a standalone tool, `prokka_tag_map.py`, for any Prokka run, and the 2023 regions
and BiG-SCAPE `Network_Annotations_Full.tsv` with the plasmid rows named (1,560 of
1,560). The tool was tested on real Prokka 1.14.6 runs with `--compliant` and `--centre`.

## 2. Supplementary tables from the 2023 paper

Emailed by Zaki Saati Santamaría on 2026-12-04; identical to the journal's supplementary.

| file | contents | sha256 |
|---|---|---|
| `spectrum.01523-23-s0001.xlsx` | File S1 — 9,183 plasmids: accession, name, size, topology, full NCBI taxonomy. **No PTU column.** | `c559ce8a...891928` |
| `spectrum.01523-23-s0002 (1).xlsx` | File S2 — the 1,029 BGC-carrying plasmids: BGC counts by type, PTU, host range, BGC bp, % coverage | `c934e751...325db0` |

Known discrepancy between paper text and table: the paper says 58% of Rhizobiales
plasmids carry BGCs and 271 plasmids carry >=2; the table gives **60.3%** and **275**.
Use the table, and say so if the figure is quoted.

## 3. PTU assignments (Redondo-Salvo 2020)

File S2 only carries PTUs for BGC-carrying plasmids (405 real labels). The full
assignments were taken from the source paper's supplementary instead:

Redondo-Salvo S, et al. "Pathways for horizontal gene transfer in bacteria revealed by a
global map of their plasmids." *Nat Commun* 11:3602 (2020).
doi:[10.1038/s41467-020-17278-2](https://doi.org/10.1038/s41467-020-17278-2)

Springer MOESM slots, copied into `data/external/`:

| local file | = paper's | contents | sha256 |
|---|---|---|---|
| `SuppData_4.xlsx` | Supp Data 1 | protein clusters | `4d231788...08f733` |
| `SuppData_5.xlsx` | **Supp Data 2** | **PTU + host range for 10,634 plasmids** | `3c564d27...d67e05` |
| `SuppData_6.xlsx` | Supp Data 3 | inter/intra-cluster density | `9c94551b...228a14` |
| `SuppData_7.xlsx` | Supp Data 4 | PTU detection performance | `d0b42984...841ed5` |
| `SuppData_8.xlsx` | Supp Data 5 | plasmid metadata | `167e8849...5fdbff` |

URL pattern: `https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-020-17278-2/MediaObjects/41467_2020_17278_MOESM<N>_ESM.xlsx`

**Host range coding** (footnote in Supp Data 2): I species, II genus, III family,
IV order, V class, VI phylum. A few rows use Arabic `4`/`6` instead of `IV`/`VI` —
8 and 6 rows respectively. Needs cleaning before use.

**Merge validation** (`scripts/merge_ptu.py`): all 9,183 of our accessions are present
in their table. PTU coverage rises **4.4% -> 38.7%** (405 -> 3,552 labelled). Of the 405
labels Zaki already had, **405 agree and 0 disagree**, so the join is sound.

## 4. rhizoSMASH

Zenodo record **16780331**, "rhizoSAMSH working model (v 0.3.1)", 2025-08-08, **AGPL-3.0**.

| file | md5 |
|---|---|
| `rhizosmash-rhizo-0.3.1.tar.gz` | `35125c5a323ed3722ed45fd4e52bb82a` |

The upstream repo `git.wur.nl/yuze.li/rhizosmash` is **private**: the project page serves
a GitLab sign-in page, the git endpoint returns 401, the API returns 404. The Zenodo
tarball is the complete release and needs nothing from the repo — it bundles 347 HMM
profiles and all 59 detection rules.

Paper: Li Y, et al. "Predicting rhizosphere-competence-related catabolic gene clusters in
plant-associated bacteria with rhizoSMASH." *Nat Commun* 16 (2025).
doi:[10.1038/s41467-025-63526-8](https://doi.org/10.1038/s41467-025-63526-8)
Docs/demo: <https://www.bioinformatics.nl/~li286/> · Web server: <https://rhizosmash.bioinformatics.nl>

**Detection rules bundled**, 59 total (54 strict, 4 relaxed, 1 loose), by substrate category:
Aromatic 16, Amino-acid 12, Carbohydrate 11, Phytohormone 10, Organic-acid 5, Amine 5.

## 4b. Annotation software and databases

**Prokka**, installed 2026-12-09 from bioconda: `prokka 1.14.6 pl5321hdfd78af_5`, with
`tbl2asn-forever 25.7.2f`, Prodigal 2.6.3, and 290 packages in all. Its annotation
databases ship inside the package (`envs/prokka/db`): kingdom BLAST sets for
Archaea/Bacteria/Mitochondria/Viruses, genus sets for Enterococcus/Escherichia/
Staphylococcus, HAMAP HMMs, and Rfam CMs. Nothing is fetched at run time. The exact
solved package list is in `logs/env_build/prokka/plan.json` (from
`scripts/install_env.sh prokka prokka=1.14.6`). The 2023 BGC run used Prokka 1.14.6 as well. Every
region GenBank of his that was checked (300 of 300 in the BGC archive) carries "Annotated
using prokka 1.14.6" in its COMMENT. Our calls reproduce his exactly on the tested
plasmids (`docs/PIPELINE.md` stage 1).

Deferred / to fetch:

| database | source | version / date | file | md5 |
|---|---|---|---|---|
| Bakta full | Zenodo **14916843** | v6.0, 2025-02-24 | `db.tar.xz`, 31.9 GB (84 GB unpacked) | `4c1115e40abfa2b464ae5dd988bdd88e` |
| Bakta light | Zenodo 14916843 | v6.0, 2025-02-24 | `db-light.tar.xz`, 1.34 GB | `4a6e059ded39e9c5537ef4137d2f5648` |
| AMRFinderPlus | NCBI, via `amrfinder_update` | recorded on install | inside the Bakta DB | — |
| KOfam | KEGG, genome.jp/ftp/db/kofam | release listing saved to `db/kofam/release_listing.html` | `profiles.tar.gz`, `ko_list.gz` | none published (gzip -t) |
| MOB-suite | `mob_init` | recorded on install | `db/mobsuite/` | — |

Bakta 1.12.x requires database scheme v6. Deferred, not downloaded: see the network note
in `docs/PIPELINE.md`.

## 5. epsSMASH (phase 2, run 2026-12-11)

Repo <https://github.com/AOHD/epsSMASH>: **public**, AGPL-3.0, last pushed 2026-11-19.
Docs <https://docs.epssmash.secondarymetabolites.org/>. Preprint
doi:[10.64898/2025.12.21.693542](https://doi.org/10.64898/2025.12.21.693542), **not peer
reviewed**, which is why rhizoSMASH leads.

Installed from GitHub source tarballs, kept in `raw/epssmash_src/`:

| file | from | md5 |
|---|---|---|
| `epssmash-main.tar.gz` | codeload.github.com/AOHD/epsSMASH/tar.gz/main, 2026-12-11 | `e9984b7b41a722472280673cc0a57827` |
| `antismash-c4c487f.tar.gz` | codeload.github.com/antismash/antismash/tar.gz/c4c487f (the commit epsSMASH's pyproject pins) | `0bad79a1f38b18fea645c0873083c16e` |

- Versions: `epsSMASH 2.0.0beta (based on antiSMASH 8.dev)`.
- Rules: 56 in three files, strict 30, relaxed 21 and loose 5. Detection uses only the
  HMMs bundled in the package. The Pfam 35.0 and ClusterBlast databases are needed only by
  annotation modules, which `--minimal` switches off.

## 5b. NCBI isolation metadata (fetched 2026-12-13)

`scripts/fetch_ncbi_metadata.py`, for the 679 plasmids carrying run-2 rCGCs (`--all` for
all 9,183). NCBI E-utilities efetch: nuccore as a 1-bp GenBank slice (header and source
feature only), then the linked BioSample XML. Raw responses are cached in
`$USAL_DATA/raw/ncbi/`; the parsed table is `derived/ncbi_metadata.csv`.
- All 679 records returned at the File S1 version; 463 distinct BioSamples, all returned.
- Filled: strain 673, BioSample 658, isolation source 357, geo_loc_name 422, collection
  date 372, host 247, env_broad_scale 89.
- A BioSample value wins over the GenBank source qualifier. Placeholders such as
  "Missing" count as empty. Values are as submitted and need curation before any
  habitat analysis: some isolation sources are a submitter's name or a phenotype.
- NCBI organism names are today's: for 93 of the 679 the genus differs from File S1,
  mostly renames. The analyses keep File S1's names.

Used by `scripts/make_rcgc_table.py`, the rCGC catalogue
(`docs/PlasmidProject_rCGC_Table_<date>.xlsx`).

## 6. Primary reference for the project

Saati-Santamaría Z. "Global Map of Specialized Metabolites Encoded in Prokaryotic
Plasmids." *Microbiol Spectr* 11:e01523-23 (2023).
doi:[10.1128/spectrum.01523-23](https://doi.org/10.1128/spectrum.01523-23) ·
PMC10434180 · Code: <https://github.com/zakisaati/plasmid_mining>

Method, for reference: RefSeq plasmid release -> filtered to Redondo-Salvo's trusted
high-quality set, >=1,000 nt, no `NG_*` -> Prokka 1.14.6 -> antiSMASH 6.1.1 ->
BiG-SCAPE 1.1.15 (mix mode, GCF cutoff 0.3, clan cutoff 0.7) vs MIBiG 3.1.
