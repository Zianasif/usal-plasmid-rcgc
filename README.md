# Catabolic gene clusters on prokaryotic plasmids

Are the catabolic gene clusters behind rhizosphere competence carried on plasmids? If they
are, part of that competence is mobile between strains, which bears on predicting how a
microbial inoculant performs in soil.

Method: take the 9,183-plasmid dataset from Saati-Santamaría 2023, which mapped
*biosynthetic* gene clusters (BGCs) with antiSMASH, and re-scan the same replicons with
**rhizoSMASH** for *catabolic* ones (rCGCs): gene clusters for degrading the compounds
plants leak from their roots. Biosynthesis versus catabolism, same DNA, same taxonomy, with
the published BGC calls kept as a negative control. **epsSMASH** (exopolysaccharide
clusters) is phase 2.

Collaboration with Zaki Saati Santamaría (MICRO-EvoTech LAB, Universidad de Salamanca), who
authored the 2023 paper and supplied the dataset.

## Where things are

| path | contents |
|---|---|
| `docs/PIPELINE.md` | **start here**: the questions, the stages, what each step decides |
| `docs/FINDINGS.md` | results, each labelled solid / provisional / not answerable / withdrawn |
| `docs/PROVENANCE.md` | every input, its source and checksum, and the integrity checks |
| `docs/ENVIRONMENT.md` | how to rebuild and run; the flag and database gotchas |
| `scripts/` | everything that produced the derived tables; `scripts/README.md` lists each in one line |
| `derived/` | the small output tables |
| `figures/` | each figure as png, svg and the csv it plots; `figures/README.md` maps them |
| `data/external/`, `spectrum.01523-23-s000*.xlsx` | the supplementary inputs |

Bulk data, environments and run outputs live **outside the repo** at
`/home/zian/usal-plasmids/`, and run to tens of GB. `scripts/fetch_zenodo.sh` re-downloads
and re-verifies the inputs.

## Running it

```bash
bash scripts/setup_env.sh                 # rhizoSMASH env; asserts the demo gives 26 regions
bash scripts/fetch_zenodo.sh              # 478 MB, md5-verified
python3 scripts/verify_fasta.py           # 9,183 FASTAs vs File S1 lengths: expect 0 mismatches
python3 scripts/build_master_table.py     # -> plasmid_master_table.csv + baseline rates
python3 scripts/merge_ptu.py              # -> _ptu.csv; expect 405 agree / 0 disagree

# scoring: run 2 (Prokka gene calls) is the primary dataset, run 1 (Prodigal) the check
nohup setsid bash scripts/run_annotation_batch.sh &   # Prokka then rhizoSMASH, restartable
ls /home/zian/usal-plasmids/work/prokka | xargs -P 6 -n 1 scripts/run_smash_one.sh run2

# figures and decks
python3 scripts/make_figures.py
/home/zian/micromamba/envs/rplots/bin/Rscript scripts/make_figures.R
python3 scripts/check_figures.py          # recomputes every plotted value from derived/
python3 scripts/make_brief_deck.py        # 13 slides, every literature claim cited
```

Full stage-by-stage plan, including BiG-SCAPE and epsSMASH, in `docs/PIPELINE.md`.

## Four things not to forget

1. **Everything per Mb, and within size bands.** Plasmid size drives raw cluster counts
   (r = +0.86), and rCGC density rises faster than size (elasticity 1.39), so fit log(size)
   as a covariate, not a fixed offset. Rhizobiales plasmids average ~500 kb against ~100 kb
   overall, so raw counts recover plasmid size and nothing else. Deciles are too coarse: fit
   size continuously.
2. **Over half the dataset can barely score an rCGC.** No plasmid under 10 kb carries one
   (0 of 2,576), and 56.6% of plasmids are under 50 kb. That is rhizoSMASH's rule structure
   (3–5 co-located genes plus 10 kb flanks), not biology. Small plasmids *do* carry BGCs, so
   the asymmetry is interesting in itself.
3. **Use rule core coordinates, not region spans.** Regions carry 10 kb flanks and are
   ~4x inflated; only 24% of summed span is core.
4. **Cluster standard errors on lineage, three ways.** 73% of PTU-labelled plasmids >= 50 kb
   sit in PTUs of 10+ near-identical members, and treating them as independent already killed
   one finding that looked solid. PTU labels cover only 39% of plasmids, so also cluster on
   host species and MOB cluster, and keep a claim only if it survives all three.

## Status (2026-12-15)

Results with a label on every claim: `docs/FINDINGS.md`.

- **Run 2 complete**, 9,168 plasmids scored, 1,507 rCGCs against 1,560 BGCs. It reproduces
  run 1. Our FASTAs are byte-identical to the 2023 inputs.
- **Solid:** catabolic and biosynthetic clusters are **largely separate axes**. At equal
  plasmid size and within genus there is no robust association and no evidence of a
  trade-off, though modest effects either way cannot be excluded.
- **Solid:** orders split into **two poles** with a flat middle. Pseudomonadales vs
  Bacillales is 38x at equal size (CI 9–160), from a very low BGC rate rather than a high
  rCGC rate.
- **Solid:** *Threonate_Erythronate* is carried by 32.5% of Rhizobiales plasmids above
  200 kb against 3.0% of others, across 39 species and 39 MOB clusters.
- **Substrate profiles:** Rhizobiales organic acids and amino acids, Pseudomonadales
  aromatic, Lactobacillales 81% sugar. The catabolic rules are not rhizosphere-specific in
  themselves.
- **Not answerable:** mobility by host range. The trend dies under PTU-clustered SEs
  (p 3.7e-05 -> 0.105); only 12 independent broad-host-range PTUs exist.
- **Function (KofamScan):** 78.5% of rule calls supported, 12.5% contradicted.
- **Families (BiG-SCAPE):** rCGC families span bacterial families more often than BGC
  families (OR 6.9). Similarity, not proof of transfer.
- **EPS (epsSMASH):** rare, 3.3% of plasmids, half on the 115 plasmids over 1 Mb.

## Citations

- Saati-Santamaría Z. *Microbiol Spectr* 11:e01523-23 (2023). doi:10.1128/spectrum.01523-23
- Redondo-Salvo S, et al. *Nat Commun* 11:3602 (2020). doi:10.1038/s41467-020-17278-2
- Li Y, et al. *Nat Commun* 16:8400 (2025). doi:10.1038/s41467-025-63526-8 — rhizoSMASH, AGPL-3.0
- Seemann T. *Bioinformatics* 30:2068 (2014). doi:10.1093/bioinformatics/btu153 — Prokka
- Aramaki T, et al. *Bioinformatics* 36:2251 (2020). doi:10.1093/bioinformatics/btz859 — KofamScan
- Robertson J, Nash JHE. *Microb Genom* 4:e000206 (2018). doi:10.1099/mgen.0.000206 — MOB-suite
