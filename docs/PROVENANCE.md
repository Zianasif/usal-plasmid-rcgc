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
  work/rhizo/<ACC>/        one rhizoSMASH output dir per plasmid
  logs/, logs/runs/        batch logs, one run log per plasmid
  db/                      database dir (empty by design, see docs/ENVIRONMENT.md)
/home/zian/micromamba/envs/rhizosmash/    the conda environment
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

## 5. epsSMASH (phase 2, not yet used)

Repo <https://github.com/AOHD/epsSMASH> — **public**, AGPL-3.0, last pushed 2026-11-19.
Docs <https://docs.epssmash.secondarymetabolites.org/>. Built on antiSMASH 7.0.
Preprint doi:[10.64898/2025.12.21.693542](https://doi.org/10.64898/2025.12.21.693542) —
**not peer reviewed**, which is why rhizoSMASH leads.

## 6. Primary reference for the project

Saati-Santamaría Z. "Global Map of Specialized Metabolites Encoded in Prokaryotic
Plasmids." *Microbiol Spectr* 11:e01523-23 (2023).
doi:[10.1128/spectrum.01523-23](https://doi.org/10.1128/spectrum.01523-23) ·
PMC10434180 · Code: <https://github.com/zakisaati/plasmid_mining>

Method, for reference: RefSeq plasmid release -> filtered to Redondo-Salvo's trusted
high-quality set, >=1,000 nt, no `NG_*` -> Prokka 1.14.6 -> antiSMASH 6.1.1 ->
BiG-SCAPE 1.1.15 (mix mode, GCF cutoff 0.3, clan cutoff 0.7) vs MIBiG 3.1.
