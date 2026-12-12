# Pipeline and analysis plan

What this analysis does, in what order, and what each step decides. Results live in
`docs/FINDINGS.md`, where to get the inputs in `docs/PROVENANCE.md`, and how to run things
in `docs/ENVIRONMENT.md`. Written 2026-12-09.

## The questions

| # | question | status |
|---|---|---|
| Q1 | Is plasmid **catabolic** potential (rCGCs) a separate axis from **biosynthetic** potential (BGCs)? | **answered: largely yes.** No robust association at equal size within genus and no evidence of a trade-off; modest effects cannot be excluded. The 1.65x coupling reported 2026-12-11 is withdrawn: its size control was too coarse (FINDINGS 13) |
| Q2 | Do orders differ in the *balance* of the two? | **answered: yes**, two robust poles (Pseudomonadales vs Bacillales/Streptomycetales) |
| Q3 | What do plasmid rCGCs degrade, and does that differ by lineage? | **answered**, confirmed on run 2; read rule by rule (FINDINGS 8) |
| Q4 | Are the rCGC calls trustworthy: gene calling, and function? | **answered 2026-12-10**: gene calls yes (run 2 = run 1); function 78.5% anchor-supported, 12.5% contradicted, concentrated in 7 rules (FINDINGS 7–8) |
| Q5 | Do rCGCs sit on plasmids that can move? | **answered 2026-12-10**: not enriched. 53% sit on transferable plasmids; the conjugative deficit fails Holm, and part of it is the transfer region's footprint (30 kb explains 42%; FINDINGS 10) |
| Q6 | Do rCGCs form families of homologous clusters across plasmids? | **Answered 2026-12-10** on core-trimmed regions: yes, rule-pure families (22% singletons); they cross genus/taxonomic-family/order boundaries more often than BGC families (robust, four SE schemes); not linked to mobility (FINDINGS 9) |
| Q7 | Where are exopolysaccharide (EPS) clusters on plasmids, and do they go with rCGCs or mobility? | **answered 2026-12-11**: rare (3.3% of plasmids), half on megaplasmids, separate DNA from rCGCs/BGCs; no robust link to rCGC content (it was leftover plasmid size) or to mobility (FINDINGS 12–13) |

Q1–Q3 rest on rhizoSMASH run 1, which called genes itself with Prodigal and carried no
functional annotation. This phase gives every plasmid a full annotation and uses it to
test those results rather than assume them.

## The stages

```
 0  INPUTS       9,183 RefSeq plasmid FASTAs (byte-identical to the 2023 inputs)
                 File S1/S2 metadata, Redondo-Salvo PTUs (39% coverage),
                 2023 antiSMASH BGC regions, accessions recovered
                        |
 1  ANNOTATE     Prokka 1.14.6 (what the 2023 BGC run used), one run per plasmid,
                 every name set explicitly and checked; genetic code 4 for
                 Mycoplasma/Spiroplasma (28 plasmids), 11 for the rest
                        |
 2  DETECT       rhizoSMASH 0.3.1 on Prokka's GenBank (--genefinding-tool none)
                 = run 2.  Run 1 (Prodigal, 2026-12-04) becomes the sensitivity check
                        |
          +-------------+--------------+------------------+
          |             |              |                  |
 3  VALIDATE      4  MOBILITY     5  FAMILIES        6  STATISTICS
    KofamScan on     MOB-suite       BiG-SCAPE on       per Mb, size as covariate,
    rCGC-region      mob_typer on    rCGC GBKs          Poisson QMLE, SEs clustered
    proteins         every plasmid   (104-cluster       on lineage; rerun Q1-Q3 on
                                     test first)        run 2
                        |
 7  PHASE 2      epsSMASH on the same annotated plasmids
```

### 1. Annotation: Prokka 1.14.6 (decided 2026-12-09)

- **Why Prokka, not Bakta.** Prokka 1.14.6 is exactly what the 2023 paper ran before
  antiSMASH. Using it puts the rCGCs on the **same gene calls as Zaki's BGCs**: same DNA,
  same genes, two detectors. That removes the gene-caller objection to the core
  comparison. Its database ships with the package, and it needs little RAM. Bakta is
  the better general annotator, but its 32 GB database is not practical on the current
  connection. Use it later, e.g. for the biodegradation project; its scripts were
  removed 2026-12-11; recover from commit 371e3ba if needed.
- **Measured, not assumed:** `scripts/check_prokka_vs_2023.py` compares our CDS calls
  with Zaki's inside his 2023 BGC regions: exact, same stop codon, or missing.
- **One run per plasmid**: Prodigal trains on its input.
- **The naming fix.** In 2023 Prokka renamed each record `<TAG>_1`, with TAG taken from
  the MD5 of the input file. That is recovered for the old output (PROVENANCE section 1)
  and prevented here:
  - `--prefix <ACC>` for the output file names;
  - `--locustag <accession without punctuation>`, which reads back to the plasmid;
  - no `--compliant` or `--centre`, the switches that make Prokka rename contigs;
  - `--genus/--species/--strain/--plasmid` from File S1, so the definition line is real.

  Then every `.gbk` is **checked**: one record, named by the accession, length equal to
  File S1, no "Genus species" placeholder. Only then is `.ok` written.
- **Settings:** `--gcode 4` for the 28 *Mycoplasma*/*Spiroplasma* plasmids (run 1 used
  11, which mis-reads TGA). `--kingdom Archaea` for the 169 archaeal plasmids. The 4
  eukaryotic or unclassified ones (all < 30 kb, no clusters) run as Bacteria.
- **Known limit, shared with 2023:** Prokka treats every sequence as linear, so a gene
  spanning the origin of a circular plasmid is split or missed. Prokka writes "linear"
  even for circular plasmids, and run 1's FASTA input has no topology, so both runs and
  the 2023 BGCs share this limit.
  - Size of the effect, estimated 2026-12-11 and not measured: if rCGCs were placed at
    random, about 55 (3.6%) would straddle the origin and be cut, mostly on smaller
    plasmids. 71 of the 1,507 run-2 regions touch a sequence end.
  - A rotation test (rerun on plasmids rotated by half their length) was proposed and
    **declined by Zian**. Report the estimate as a limitation.
- Output: `work/prokka/<ACC>/`. Script `scripts/run_prokka.py` (restartable). The whole
  stage, with checks, runs as `scripts/run_annotation_batch.sh`.

**Test, 2026-12-09.** Five plasmids: *Lactococcus* 69 kb, *Oligotropha* 133 kb,
*S. medicae* pSMED02 1.25 Mb, NAH7 82 kb, and *Spiroplasma* 29 kb at gcode 4.
- **Naming:** all five passed the check. LOCUS is the accession, the length is File S1's,
  the organism and plasmid names are real, and locus tags read like `NC017536_00001`.
- **Same gene calls as 2023:** on the three that carry 2023 BGCs, 122 of 122 of Zaki's
  Prokka CDS are reproduced exactly (start, stop, strand).
  His region files hold 10 more small ORFs. They were added by antiSMASH's own
  lanthipeptide precursor search (`allorf_…`, 0.8% of all his CDS), are not Prokka calls,
  and are counted apart.
- **rhizoSMASH run 2 vs run 1:** identical region counts, and 8 of 8 rule hits matched.
  Two cores moved by 9 and 21 bp, which is start-codon choice.
- **Annotation is informative:** on NAH7 Prokka names the naphthalene dioxygenase
  subunits, salicylate hydroxylase and metapyrocatechase. Only 7% of rule genes are
  "hypothetical protein".
- **Cost:** about 190 MB RAM per run. At 2 CPUs a run takes about 9 s plus 0.12 s/kb, so
  the full batch at 5 parallel jobs takes about 11 h. rhizoSMASH run 2 takes about 3 s per
  plasmid.
- **No 2023 BGC sits on a code-4 plasmid,** so the genetic-code fix cannot affect the
  2023 comparison. 19 of the 2023 regions are on archaeal plasmids. `--kingdom` changes
  only names and RNA calls, not Prodigal's CDS, so the full check will show any effect.

### 2. Detection: rhizoSMASH run 2

rhizoSMASH reads Prokka's GenBank with `--genefinding-tool none`, so it uses Prokka's gene
calls instead of making its own (`scripts/run_smash_one.sh run2`). Output
`work/rhizo_prokka/<ACC>/`.

**Run 1 vs run 2 is the gene-caller sensitivity test.** Per plasmid: region counts,
overlap of rule cores, and rule identity. High concordance means Q1–Q3 stand as
written. Where they disagree, we look at why: genetic code, the origin-spanning genes,
or fragmented genes. **Run 2 becomes the primary dataset for the paper**: it shares the
2023 gene calls, has annotation, and uses the correct genetic code. Run 1 is reported as
the robustness check.

### 3. Validation: KofamScan

KEGG Orthology assignment with KOfam's per-KO score thresholds. It is an annotation
independent of both Prokka and rhizoSMASH.

- **Scope:** the proteins of the rCGC regions (about 1,500 regions, tens of thousands of
  proteins), not the whole 9,180-plasmid proteome. The question is whether the rCGC calls
  are right, and Prokka already annotates everything else. A whole-proteome KEGG run is
  possible later if a question needs it.
- **Test:** for each rule, a curated table of the KEGG pathway(s) it should belong to
  (e.g. `Catechol_ortho` -> benzoate degradation, catA/catB/catC). Per rCGC, measure
  the fraction of rule-core genes whose KO falls in the expected pathway. Rules with
  weak support get flagged, and their results reported with that caveat or dropped.
  That is the precision check run 1 never had.
- Prokka's own product names on the same genes are a second, independent check.

**Done 2026-12-10** (results in FINDINGS 8). KofamScan 1.3.0 on 36,910 proteins took 33 min
at 8 CPUs (`scripts/run_kofamscan.sh run2 8`). Notes for rerunning:
- The key is built from **EC numbers** in KEGG's `ko_list`. A KO whose definition carries
  no full EC is invisible to it. Three such misses were found: vanB K03863, β-xylosidase
  K17641, and tyramine oxidase K25271/K25272. Check new rules for this.
- Each rCGC gets a **state**: supported, consistent, contradicted or silent. Contradicted
  (KOs present, none expected) is evidence against the rule. Silent (no KO) is not.
- The sensitivity reruns count only the rCGCs on a keep list: `USAL_RCGC_KEEP`, read by
  `analyse.py` and `substrate_profiles.py`. Unset, the outputs are byte-identical to
  before.

### 4. Mobility: MOB-suite

`mob_typer` on every plasmid gives:
- relaxase (MOB) type, mating-pair-formation (MPF) type, oriT, replicon type;
- a **predicted mobility class**: conjugative, mobilizable or non-mobilizable;
- MOB-suite's own plasmid cluster IDs;
- a predicted host range.

What it is for:
- **Q5, the part of the original thesis that is testable here.** Are rCGCs more common
  on conjugative or mobilizable plasmids than on non-mobilizable ones, at equal size and
  within order? This is a different question from host range (section 5 of FINDINGS),
  and mobility class is available for *every* plasmid, not just the 39% with a PTU.
- **A third lineage label for clustering.** MOB-suite cluster IDs should cover nearly
  all plasmids. That fixes the uneven-PTU-coverage problem in the clustered SEs. Verify
  coverage before relying on it.
- The same pseudo-replication rule applies: a claim must survive lineage clustering.

### 5. Families: BiG-SCAPE

Staged since 2026-12-04 (`scripts/run_bigscape.sh`, 104 clusters in four
complete rule groups). The question is whether BiG-SCAPE, which is built around
biosynthetic domains, groups catabolic clusters by real homology or dumps them as
"no biosynthetic genes". Run it on run-2 GBKs once those exist. If it fails, rCGC
families need another approach, e.g. clustering on shared KOs or protein identity.

**Run 2026-12-10** on the run-2 subset (105 clusters; FINDINGS 9). On run 2,
`select_bigscape_subset.py` (removed 2026-12-11; recover from commit 371e3ba if needed) must read the rule from the protocluster features only:
Prokka gives every CDS a `/product=` too, and a whole-file search matched nothing. Fixed;
on run 1 the fixed script reproduces the original 104-cluster manifest byte for byte.
`BIGSCAPE_CORES` sets the core count (default 6).

**Full set, core-trimmed, 2026-12-10.** On full regions the 10 kb flanks dominate, so
every region is trimmed to its proto_core span (`trim_regions_to_core.py`, bigscape
env), rCGCs and the 2023 BGCs alike, and both run with identical settings (31 min each,
6 cores). `bigscape_families.py` then gives the statistics and figures; with
`USAL_RCGC_KEEP` it reruns them on a KofamScan keep set.

### 6. Statistics (fixed rules, see FINDINGS section 4)

- Everything per Mb, and log(size) as a **free covariate** (elasticity 1.39), never a
  fixed offset.
- Poisson quasi-likelihood, **SEs clustered on lineage**: PTU, species, and MOB-suite
  primary cluster. MOB is used automatically when `mobsuite_typing.csv` is in the run's
  folder; `run_analyses.sh` copies it there. A claim stands only if it survives every
  scheme.
- Compare within size bands. Over half the dataset (plasmids < 50 kb) can barely carry
  an rCGC.
- Rule-core coordinates, not region spans.
- **Correct for multiple testing (added 2026-12-11).** Within each family of tests (the
  order terms of one model, the outcomes of one comparison), apply Holm to the largest p
  over the clustering schemes. A claim is robust only if Holm < 0.05; FDR-only (BH < 0.05)
  results are reported as such. `scripts/audit_statistics.py` also checks every term with
  a species-level bootstrap stratified by order (few-cluster check).

Scripts `order_models_clustered.py` and `substrate_profiles.py` are re-pointed at run 2
once it exists.

### 7. Phase 2: epsSMASH (run 2026-12-11)

- epsSMASH 2.0.0beta, own env `epssmash`, on the Prokka GenBanks (`--genefinding-tool none
  --minimal`, strictness loose). Strict, relaxed and loose tiers are recovered from the
  rule files.
- Commands, in order:
  1. `scripts/run_smash_one.sh eps`, one call per plasmid;
  2. `scripts/eps_collect.py`;
  3. `scripts/eps_analysis.py`.
- The 15 plasmids with no Prokka CDS fail by design.
- Analysed at two tiers, all calls and strict, and a claim must hold in both.
- **Rerun every test without plasmids > 1 Mb** (section 7 of the script), because half of all
  EPS regions sit on 115 megaplasmids. Losing significance in that subset does not by itself
  show a megaplasmid effect: test the difference (an interaction), as
  `audit_size_control.py` does.

### Size-control audit and figures

- **Every size-adjusted claim must hold under three size models**: log size as a line, a
  quadratic curve and a 6-df spline. Never control size with ten groups alone: the largest
  group spans 0.45–2.66 Mb and leaks size into the comparison (FINDINGS 13).
- Commands, in order:
  1. `scripts/audit_size_control.py` (a few minutes);
  2. `scripts/make_figures.py`, then `scripts/make_figures.R` (R env `rplots`);
  3. `scripts/check_figures.py`, which recomputes every plotted value from `derived/`;
  4. `scripts/make_progress_deck.py`, which runs the checker and its own number checks, and
     stops if either fails;
  5. `scripts/make_brief_deck.py`, the short version, with the same checks. Its citations and
     the statement each paper supports are in `docs/brief_deck_references.csv`.

## Decision points

| after | decision |
|---|---|
| Prokka test on 5 plasmids | **passed 2026-12-09**: gene calls identical to 2023, run 2 = run 1; full batch launched |
| full Prokka batch | **yes, 2026-12-10**: 39,205 of 39,205 2023 CDS reproduced on all 1,029 BGC plasmids |
| run 1 vs run 2 | **no change**: 1,507 vs 1,506 rCGCs, 0 of 30 order-model terms flip; run 2 is primary |
| KofamScan | **30 rules supported, 11 partial, 7 weak**; Q1 and the Q2 poles survive dropping contradicted calls; Rhodospirillales/Xanthomonadales rate and the Amino-acid composition test do not. Five key fixes pending, none changes a robust result |
| MOB-suite | **a result, and it is negative**: no enrichment on mobile plasmids. MOB cluster added as third SE scheme; every robust Q2 term survives it |
| BiG-SCAPE test | **not for families on full regions** (flanks dominate); core-trimmed rerun chosen |
| BiG-SCAPE, full set trimmed | **a result**: rCGC families spread across lineages more than BGC families (genus OR 2.5, taxonomic family 6.9, order 11; robust, holds on both KofamScan sets); mobility no effect |
| BiG-SCAPE trimming check, 2026-12-11 | **rationale holds**, checked in the 1.1.8 code and the BiG-SCAPE 2.0 paper (FINDINGS 9a). Our BGC families differ from Zaki's 2023 run (ARI 0.57; ours coarser), which makes the rCGC-vs-BGC spread comparison conservative (`scripts/compare_bigscape_2023.py`). **Pending, deferred by Zian:** rerun rCGCs and BGCs with BiG-SCAPE 2.0 (full regions with core-aware alignment, and `--record-type proto_core`) as a sensitivity check |
| epsSMASH, 2026-12-11 | **a census, not an association**: positive control passes (succinoglycan on every pSymB, no pSymA). Robust: Enterobacterales and Bacillales lower than Rhizobiales. EPS–rCGC coupling is not robust (leftover size); the mobilizable excess sits mainly above 1 Mb and fails the both-tiers rule; conjugative deficit holds for all calls but not strict (provisional) |
| correctness audit, 2026-12-11 | **data and code correct**: 0 mismatches from raw outputs, every table reproduces byte for byte. **Statistics tightened**: Holm now required. Lost: Lactobacillales rate, Xanthomonadales/Rhodospirillales/Micrococcales, the conjugative deficit; BiG-SCAPE c0.30 genus/order FDR-only. Q1 reworded (FINDINGS 11) |
| size-control audit, 2026-12-12 | **two claims withdrawn**: the 1.65x rCGC–BGC coupling (1.40, p 0.053 with a curve; 1.14 without shared DNA) and the robustly lower Enterobacterales rCGC rate (Holm 0.040 with a line, 0.18–0.23 with a curve). **Holds under all three size models**: the Q2 poles, the lower Bacillales rate, the Q6 spread across taxonomic families, the EPS order deficits. The rCGC claims also hold on both KofamScan-filtered sets (the EPS ones do not use rCGC calls); KofamScan rerun from scratch is byte-identical (FINDINGS 13f) |

## Where each output goes

| stage | bulk output (outside repo) | small table (in `derived/`) |
|---|---|---|
| 1 | `work/prokka/<ACC>/` | check flags in `logs/prokka_failures.txt`; gene-call match to 2023 |
| 2 | `work/rhizo_prokka/<ACC>/` | `rcgc_counts_prokka.csv`, `rcgc_run1_vs_run2.csv` |
| 3 | `work/kofam/<run>/` | `rule_expected_kos.csv` (key), `rcgc_kofam_support.csv`, `rule_kofam_support.csv`, keep lists `rcgc_keep_{nocontra,anchor}.csv` |
| 4 | `work/mobsuite/<ACC>/` | `mobsuite_typing.csv` |
| 5 | `work/bigscape_subset{,_run2,_run2_core}/`, `work/bigscape_{rcgc,bgc}{,_core}/` | `bigscape_subset_manifest.csv` (run 1), `run2/bigscape_subset_manifest.csv`, `run2/bigscape_{clusters,families,stats}.csv`; figures in `figures/bigscape_*` |
| 6 | | `derived/run2/` (primary), `derived/run1_rerun/` (control), `derived/run2_nocontra/`, `derived/run2_anchor/` (KOfam sensitivity), each with `reports/` and `findings_*_vs_*.csv` |
| 7 | `work/epssmash/<ACC>/` | `derived/eps/`: `eps_counts.csv`, `eps_protoclusters.csv`, `eps_models.csv`, reports `eps_collect.txt`, `eps_analysis.txt` |

## Why Bakta was deferred: the network (2026-12-09)

Installing Bakta stalled: package downloads ran at about 60 KB/s with long stalls, and
Zenodo, KEGG and NCBI served 2–12 KB/s. **Windows measured the same speeds as WSL, so it
is the connection, not WSL.** At those rates the Bakta env takes hours and the 32 GB
database takes days. Nothing was half-installed: the interrupted env was removed.

This is why annotation switched to Prokka, whose database ships with its package. The
Bakta scripts were removed 2026-12-11; recover from commit 371e3ba if needed. The other databases:
```bash
bash scripts/fetch_annotation_dbs.sh kofam       # KEGG profiles + ko_list
bash scripts/fetch_annotation_dbs.sh mobsuite
```
Every download resumes after a drop and is checked against the publisher's md5 before
unpacking. Options for Bakta later: run it on a faster connection (e.g. the university network), fetch
the database elsewhere and copy it over, or run the annotation stage on a server, which
also removes the 7.6 GB RAM limit.
