# scripts/: one line each

39 scripts, in the order the pipeline runs them. Commands and run times are in
`docs/ENVIRONMENT.md`; the reasoning behind each stage is in `docs/PIPELINE.md`. Stages 0–4
also run as a Nextflow pipeline (`main.nf`, started with `nf.sh`). Every Python script
takes its paths from `usal_paths.py`.

**Setup**
| script | does |
|---|---|
| `setup_env.sh` | rebuilds the validated `rhizosmash` env (never modify that env) |
| `install_env.sh` | builds any other env on a slow, stalling connection (resumable downloads) |
| `fetch_zenodo.sh` | downloads and md5-checks the 2023 paper's Zenodo data |
| `fetch_annotation_dbs.sh` | downloads the KOfam and MOB-suite databases |
| `usal_paths.py` | every path in one place (imported by the Python scripts) |
| `nf.sh` | runs the Nextflow pipeline |

**0. Inputs**
| script | does |
|---|---|
| `verify_fasta.py` | the 9,183 FASTAs against File S1 lengths |
| `build_master_table.py` | File S1 + S2 → `plasmid_master_table.csv` |
| `merge_ptu.py` | adds the PTU / host-range columns (Redondo-Salvo) |
| `recover_bgc_accessions.py` | maps the 2023 BGC regions back to plasmid accessions |
| `fetch_ncbi_metadata.py` | strain, isolation source, host, place and date from NCBI nuccore + BioSample → `ncbi_metadata.csv` (raw responses cached) |
| `make_rcgc_table.py` | the rCGC catalogue: `rcgc_table_run2.csv`, `rcgc_rule_hits_run2.csv` and `docs/PlasmidProject_rCGC_Table_<date>.xlsx` |

**1–2. Detection (rhizoSMASH run 1 and run 2, Prokka)**
| script | does |
|---|---|
| `run_smash_one.sh` | one plasmid through rhizoSMASH run 1, run 2, or epsSMASH (`run1`, `run2`, `eps`) |
| `run_prokka.py` | Prokka 1.14.6 on every plasmid, restartable |
| `check_prokka_gbk.py` | checks one Prokka GenBank (name, length, single record) |
| `run_annotation_batch.sh` | Prokka → rhizoSMASH run 2 → KofamScan inputs, end to end |

**Q1–Q3. rCGC rates, orders, independence from BGCs**
| script | does |
|---|---|
| `analyse.py` | counts per plasmid (`rcgc_counts_full.csv`), size bands, first models, follow-ups A–C |
| `order_models_clustered.py` | the order models with SEs clustered on PTU / species / MOB |
| `substrate_profiles.py` | rCGC substrate profiles per order (FINDINGS 6) |
| `run_analyses.sh` | re-runs the three above on one run (`run1`, `run2`, KOfam-filtered) |

**3. KofamScan (are the rCGC calls right?)**
| script | does |
|---|---|
| `kofam_prepare.py` | proteins of every rCGC region → `proteins.faa` |
| `run_kofamscan.sh` | KofamScan on them |
| `rule_expected_kos.py` | the key: which KEGG orthologs each rule should find |
| `kofam_support.py` | scores each rCGC against the key; writes the keep lists |

**4. MOB-suite (Q5, mobility)**
| script | does |
|---|---|
| `run_mobsuite_batches.py` | `mob_typer` on every plasmid, in batches |
| `mobsuite_summary.py` | → `mobsuite_typing.csv` |
| `mobility_models.py` | are rCGCs enriched on mobilizable / conjugative plasmids? |

**5. BiG-SCAPE (Q6, families)**
| script | does |
|---|---|
| `trim_regions_to_core.py` | trims region GBKs to their core (bigscape env) |
| `run_bigscape.sh` | BiG-SCAPE 1.1.8 on one folder of GBKs; builds the Pfam index if missing |
| `bigscape_families.py` | families and lineage-spread statistics (`bigscape_*.csv` in `derived/`) |

**7. epsSMASH (Q7, exopolysaccharides)**
| script | does |
|---|---|
| `eps_collect.py` | epsSMASH outputs → `derived/eps/` tables |
| `eps_analysis.py` | census, order rates, co-occurrence, mobility, megaplasmid check |

**Audit and outputs**
| script | does |
|---|---|
| `audit_raw_counts.py` | recounts every headline number from the raw tool outputs |
| `audit_statistics.py` | multiple testing (Holm), few-cluster bootstrap, Q1 as an estimate (superseded by the next script) |
| `audit_size_control.py` | refits every size-adjusted claim under several size models, on run 2 and both KofamScan-filtered sets (FINDINGS 13) |
| `make_figures.py` | the matplotlib figures in `figures/`: substrate matrix, family spread |
| `make_figures.R` | the ggplot2 figures in `figures/` (env `rplots`) |
| `check_figures.py` | recomputes every plotted value from `derived/`; fails on any mismatch |
| `make_brief_deck.py` | the slide deck: results, the papers behind them, the take-home message. Stops if a number or a figure doesn't match the data; citations come from `docs/brief_deck_references.csv` |

**Removed 2026-12-11:** one-off spreadsheet peeks and early collectors (`peek_xlsx.py`,
`summarise_s1_s2.py`, `ptu_coverage.py`, `collect_rcgc.py`, `harvest.py`); the deferred Bakta
route (`run_bakta.py`, `run_rhizo_bakta_one.sh`, `setup_annotation_envs.sh`); the BiG-SCAPE
feasibility subset (`select_bigscape_subset.py`; `prep_pfam.sh` is now inside
`run_bigscape.sh`). Merged: `analyse2-4.py` into `analyse.py`; `run_one.sh`,
`run_rhizo_prokka_one.sh` and `run_epssmash_one.sh` into `run_smash_one.sh`.
`run_mobsuite_one.sh` gave way to the batch runner.
