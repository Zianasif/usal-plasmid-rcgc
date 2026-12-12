# Findings

Full dataset complete: **9,180 of 9,183 plasmids scored**, 1,506 rCGCs. 2026-12-04.
Updated 2026-12-09: order models refit with lineage-clustered SEs (section 2), substrate
profiles redone on the full set (section 6).
Updated 2026-12-10: run 2 on Prokka gene calls reproduces sections 1–6 (section 7) and is
now the primary dataset; KofamScan precision check (section 8); BiG-SCAPE test (section 9);
MOB-suite mobility (section 10), whose MOB clusters are now the third clustering scheme.
Updated 2026-12-10 (evening): BiG-SCAPE on the full core-trimmed set, rCGCs vs BGCs under
identical settings (section 9): rCGC families cross genus, taxonomic-family and order
boundaries more often than BGC families; mobility does not explain it.
Updated 2026-12-11: **correctness audit (section 11)**. Every count and table reproduces
from the raw tool outputs. Three claims are reworded: Q1 is not "nothing remains" (a
modest one-way coupling), and four order terms plus the conjugative deficit do not survive
correction for multiple testing.
Updated 2026-12-11 (evening): **epsSMASH on 9,168 plasmids (section 12, Q7)**. EPS
clusters are rare (3.3% of plasmids) and half sit on megaplasmids. Their apparent links to
rCGC content and to mobilizable plasmids are not robust (reasons corrected in section 13).
Updated 2026-12-12: **size-control audit (section 13)**. The 2026-12-11 audit checked that
the numbers reproduce, not that the models control plasmid size well enough. Refitting
every size-adjusted claim under several size models withdraws the 1.65x rCGC-BGC coupling
and the lower Enterobacterales rCGC rate. The two poles, the lower Bacillales rate and the
wider spread of rCGC families hold under all of them. **Where an older section disagrees
with section 13, section 13 is right.**

Three plasmids failed (1,016 / 1,055 / 1,109 bp — rhizoSMASH reported "all records
skipped", no genes callable). 56 other sub-1.2 kb plasmids succeeded, so it is specific to
those three. They sit far below the 50 kb rCGC floor and cannot carry a cluster; treating
them as zero changes nothing. Recorded, not silently dropped.

Headline totals: **1,506 rCGCs (1.64/Mb) vs 1,560 BGCs (1.70/Mb)**. 678 plasmids (7.4%)
carry at least one rCGC; 1,029 (11.2%) carry at least one BGC.

Every claim is labelled **[solid]**, **[provisional]**, **[not answerable]** or
**[withdrawn]**. Keep the labels honest — that is the point of this file.

---

## 1. rCGC and BGC content: largely separate axes [solid as "no robust association, no evidence of a trade-off"; revised 2026-12-12]

The core result, and it is what makes this a new paper rather than a restatement.

**State it as:** "At equal plasmid size and within genus, we found no robust association
between catabolic and biosynthetic gene cluster content, and no evidence of a trade-off,
although modest effects in either direction cannot be excluded."

*Audit 2026-12-12 (section 13): the correlations below are right. The 2026-12-11 audit had
added a one-way coupling, 1.65x more rCGCs on plasmids with a BGC. That estimate came from
a model with ten size groups, which left plasmid size in the comparison. With size as a
smooth curve it is 1.40 (1.00-1.97, p 0.053), and 1.14 (0.82-1.58) once clusters that share
DNA are removed. It is withdrawn. Neither "independent" nor "no trade-off" follows from
this: the intervals are wide.*

Correlations must be computed **within order and size band**. Pooled across the dataset,
taxonomy and size each induce correlation because orders differ in both rates:

| stratification | Pearson | Spearman |
|---|---|---|
| pooled, >=50 kb (n=3,984) | +0.070 | +0.353 |
| order mean removed | +0.017 | +0.200 |
| **median across 22 order x size strata** | **+0.027** | **+0.085** |

Within strata the association is essentially zero. For context,
r(size, rCGC) = **+0.852** — size is the dominant driver of raw counts, and it is what
produced the misleading pooled numbers.

Two strata do show real positive association: Enterobacterales 200 kb–1 Mb
(Pearson +0.419, n=181) and Clostridiales 50–200 kb (+0.238, n=41). Worth a look, not
enough to disturb the overall conclusion.

This is also the answer to Zaki's emailed question — *"Why did you ask for antiSMASH
output from 2023? If you will use another tool, this paper should not focus on antiSMASH
at all, right?"* The old output is the negative control. Without it this result cannot be
stated at all.

## 2. A catabolic-versus-biosynthetic axis across orders [solid]

Ratio of rCGC/Mb to BGC/Mb, plasmids >=50 kb, orders with n>=40:

| order | n | Mb | rCGC/Mb | BGC/Mb | ratio |
|---|---|---|---|---|---|
| Pseudomonadales | 143 | 17.9 | 2.06 | 0.33 | **6.17** |
| Micrococcales | 51 | 7.1 | 2.40 | 0.85 | 2.83 |
| Sphingomonadales | 78 | 20.6 | 2.91 | 1.89 | 1.54 |
| Rhodobacterales | 148 | 25.1 | 2.51 | 1.72 | 1.47 |
| Rhizobiales | 413 | 241.0 | 2.94 | 2.05 | 1.44 |
| Burkholderiales | 166 | 80.6 | 2.89 | 2.17 | 1.33 |
| Lactobacillales | 206 | 20.0 | 2.50 | 2.20 | 1.14 |
| Enterobacterales | 1429 | 174.1 | 0.52 | 0.68 | 0.76 |
| Streptomycetales | 49 | 13.5 | 1.11 | 4.94 | **0.22** |
| Bacillales | 397 | 62.5 | 0.37 | 2.05 | **0.18** |
| Vibrionales | 75 | 10.3 | 0.00 | 0.68 | 0.00 |

Two opposite poles: *Pseudomonas* plasmids are catabolism-loaded and biosynthesis-poor;
*Streptomyces* and *Bacillus* plasmids are the reverse. This is a cleaner organising result
than anything about Rhizobiales, and it is only visible because both cluster types were
measured on the same replicons.

### Refit with lineage-clustered SEs, 2026-12-09

`scripts/order_models_clustered.py` -> `derived/order_models_clustered.csv`. The old model
here (negative binomial, log-Mb offset, naive SEs) had alpha at the boundary and treated
every plasmid as independent. That is the setup that made the section-5 trend look solid,
so it was refit before any of it is published. What changed:

- **Poisson quasi-likelihood with cluster-robust SEs.** The sandwich covers both
  overdispersion and within-lineage correlation. The NB fit had already collapsed to
  Poisson (alpha = 4.7e-07).
- **log(size) as a free covariate**, not a fixed offset. Fitted elasticity **1.39**
  (CI 1.23–1.55), clearly super-linear, so the old offset under-corrected and
  penalised orders with small plasmids. Rate ratios below are *at equal plasmid size*.
- **Clustered two ways.** On PTU (unlabelled plasmids as their own cluster), and on host
  species. PTU labels cover only 52% of these plasmids and very unevenly: Enterobacterales
  78%, Sphingomonadales 8%, Streptomycetales 0%. Where coverage is poor, PTU clustering
  alone is anti-conservative. **A claim counts only if it survives both.**
- Size specification checked: linear, quadratic and five size bands give the same
  conclusions (`derived/order_models_size_sensitivity.csv`).

**The axis itself survives.** Stacked model: one rCGC row and one BGC row per plasmid.
The order x type interaction is the order's rCGC:BGC ratio relative to Rhizobiales
(709:493 = 1.44), at equal size:

| order | rCGC:BGC | vs Rhizobiales | 95% CI (species) | p (PTU) | p (species) |
|---|---|---|---|---|---|
| Pseudomonadales | 37:6 | **7.39** | 1.95–28.1 | 0.00055 | 0.0033 |
| Micrococcales | 17:6 | 3.29 | 1.10–9.79 | 0.043 | 0.033 |
| Rhodobacterales | 63:43 | 1.57 | 0.96–2.59 | 0.17 | 0.074 |
| Lactobacillales | 50:44 | 1.53 | 1.00–2.33 | 0.21 | 0.049 |
| Sphingomonadales | 60:39 | 1.34 | 0.94–1.93 | 0.26 | 0.11 |
| Clostridiales | 13:13 | 1.02 | 0.46–2.24 | 0.97 | 0.97 |
| Enterobacterales | 91:119 | 0.97 | 0.52–1.81 | 0.94 | 0.92 |
| Burkholderiales | 233:175 | 0.85 | 0.56–1.29 | 0.53 | 0.44 |
| Rhodospirillales | 56:53 | 0.82 | 0.59–1.15 | 0.49 | 0.25 |
| Corynebacteriales | 34:40 | 0.74 | 0.36–1.53 | 0.48 | 0.41 |
| Bacillales | 23:128 | **0.20** | 0.10–0.39 | 1.7e-05 | 3.0e-06 |
| Streptomycetales | 15:67 | **0.18** | 0.12–0.28 | 3.7e-10 | 2.2e-15 |

Joint test that the balance differs across orders: p = 1.6e-24 (PTU), 1.5e-21 (species).
Pole against pole: Pseudomonadales vs Bacillales **37x** (CI 8.9–157, species), vs
Streptomycetales **40x** (CI 10–160). Excluded for a zero count: Spirochaetales,
Thiotrichales (both types), Vibrionales (no rCGC), Xanthomonadales (no BGC).

**How to state it.** This is two poles and a flat middle, not a gradient. Eight orders
cannot be told apart from Rhizobiales. Micrococcales leans catabolic but rests on 6 BGCs
at p ~ 0.04, so it is provisional. Quote the CIs: the Pseudomonadales one is wide because
its denominator is six BGCs.

**The Pseudomonadales pole is partly the classic degradative plasmids.** 11 of its
plasmids carry a naphthalene rule: NAH7, pWW0, pDTG1, pND6-1, pNAH20, pWW53, pDK1 and
relatives, most of them IncP-9 / PTU-P9. They were isolated and sequenced *because* they
degrade aromatics, so RefSeq over-represents them. Without them the ratio is **4.83**
(CI 1.37–17.0, p = 0.0074 PTU / 0.014 species). Without every *P. putida* plasmid it is
5.08 (p <= 0.0099). The pole survives at about two-thirds the size. State the
ascertainment issue in the paper.

**rCGC rate alone, at equal size** (the old model's question, refit):

| order | old RR (NB offset) | new RR | 95% CI (PTU) | p (PTU) | p (species) |
|---|---|---|---|---|---|
| Xanthomonadales | 0.05 | 0.11 | 0.02–0.75 | 0.024 | 0.031 |
| Bacillales | 0.13 | **0.22** | 0.12–0.40 | 1.4e-06 | 1.8e-08 |
| Enterobacterales | 0.18 | **0.36** | 0.19–0.69 | 0.0019 | 0.0034 |
| Streptomycetales | 0.38 | **0.46** | 0.28–0.75 | 0.0021 | 0.0064 |
| Rhodospirillales | 0.57 | 0.65 | 0.44–0.96 | 0.031 | 0.040 |
| Corynebacteriales | 0.53 | 0.69 | 0.35–1.35 | 0.28 | 0.25 |
| Clostridiales | 0.49 | 0.77 | 0.39–1.50 | 0.44 | 0.57 |
| Burkholderiales | 0.98 | 0.89 | 0.71–1.12 | 0.33 | 0.14 |
| Sphingomonadales | 0.99 | 1.30 | 0.93–1.81 | 0.12 | 0.015 |
| Pseudomonadales | 0.70 | 1.34 | 0.67–2.68 | 0.42 | 0.45 |
| Rhodobacterales | 0.85 | 1.43 | 0.92–2.22 | 0.11 | 0.029 |
| Micrococcales | 0.82 | 1.50 | 0.81–2.75 | 0.19 | 0.093 |
| Lactobacillales | 0.85 | **1.85** | 1.11–3.10 | 0.019 | 0.00011 |

Robustly lower than Rhizobiales: Bacillales, Enterobacterales, Streptomycetales,
Rhodospirillales, and Xanthomonadales (one rCGC in 63 plasmids). *KOfam check, section 8:
Rhodospirillales and Xanthomonadales do not survive removing the rCGCs KOfam
contradicts, so they are now [provisional]. The other three hold. Every robust term in
this section also holds with SEs clustered on MOB-suite cluster (section 10).* Robustly higher:
Lactobacillales, which is sugar-utilisation operons (section 6). *Audit, section 11: with
Holm correction over the 13 order terms, only Bacillales and Enterobacterales stay
significant; Streptomycetales holds at FDR level; Lactobacillales does not (Holm 0.20), so
it is [provisional]. The balance poles all hold.* *Size audit, section 13: the model above
takes log size as a straight line. Once size may curve, which fits better, **only Bacillales
stays significant after Holm** among the lower rates. Enterobacterales becomes 0.43-0.45
(Holm 0.18-0.23) and Lactobacillales 2.4 (Holm 0.001), so both depend on the size model.*
The deficits shrank
everywhere because the old offset penalised small plasmids. Three of the old results do
not survive (see Withdrawn).

**Pseudomonadales reinstated, with a correction.** This claim was withdrawn earlier for
bad sampling; the full census supports it. Zaki's paper dismisses Pseudomonas plasmids as
near-empty (2 BGCs across 109 plasmids). They are not empty: they carry catabolic clusters
at about 6x their biosynthetic rate. A negative result in his work becomes a positive one
here. **But the refit shows where the ratio comes from:** at equal size their rCGC rate is
ordinary (1.34, not significant). The pole is a *very low BGC rate*, not an unusually high
rCGC rate. Say it that way.

## 3. The size floor, whole dataset [solid]

| band | n | Mb | rCGC | BGC | rCGC/Mb | BGC/Mb |
|---|---|---|---|---|---|---|
| <10 kb | 2576 | 12.6 | **0** | 34 | 0.00 | 2.70 |
| 10–50 kb | 2620 | 73.0 | 18 | 170 | 0.25 | 2.33 |
| 50–200 kb | 2933 | 296.8 | 176 | 308 | 0.59 | 1.04 |
| 200 kb–1 Mb | 936 | 344.8 | 697 | 691 | 2.02 | 2.00 |
| >1 Mb | 115 | 190.1 | 615 | 357 | **3.23** | 1.88 |

Zero rCGCs on 2,576 plasmids under 10 kb, while those same plasmids carry 34 BGCs. The
floor is rhizoSMASH's rule structure — 3–5 co-located genes plus 10 kb flanks — not a
general limit on cluster detection. A compact BGC fits on a small plasmid; an rCGC cannot.

The dataset's median plasmid is 37.7 kb, so **more than half of it cannot score an rCGC
whatever it contains.** Compare within size bands, never pooled, and state this openly.

## 4. Statistics [solid]

- Counts are zero-inflated and overdispersed (51% zeros, variance/mean = 2.93 in
  Rhizobiales). Not t-tests, not Poisson with model-based SEs. For inference use Poisson
  quasi-likelihood with cluster-robust SEs. The sandwich covers the overdispersion, and NB
  fits collapse to alpha ~ 0 once order is in the model anyway.
- rCGC/Mb rises **super-linearly** with size (elasticity 1.39, CI 1.23–1.55), so a fixed
  log-Mb offset under-corrects. Fit log(size) as a free covariate, or stratify.
- **Cluster standard errors on lineage, two ways.** 73% of PTU-labelled plasmids >= 50 kb
  sit in PTUs of 10 or more near-identical members (PTU-I1 alone has 101). Treating them
  as independent inflates significance badly; see section 5 for a claim that dies this
  way. But PTU labels cover only 39% of the dataset, unevenly by order, so also cluster
  on host species. Keep a claim only if it survives both.
- Use rule **core** coordinates, not region spans, for coverage: only 24% of summed span
  is core, the rest is flanking padding. Zaki's Figure 2 legend flags the same trap for BGCs.
- **Correct for multiple testing** (added after the 2026-12-11 audit, section 11). Holm
  over each family of tests, applied to the largest p across clustering schemes. Before
  this, four order terms and the conjugative deficit were being called robust on
  uncorrected p between 0.02 and 0.05.

## 5. The mobility question is NOT answerable with this dataset [not answerable]

This was the project's thesis — that rCGCs ride on mobile plasmids, so rhizosphere
competence is transferable. The dataset cannot settle it, and the way it fails is instructive.
*The mobility-class version, which every plasmid has, IS testable and is answered in
section 10: rCGCs are not enriched on mobile plasmids, though 53% sit on transferable ones.
This section is about host range.*

Raw rates by Redondo-Salvo host-range grade (>=50 kb):

| grade | n | Mb | rCGC/Mb | BGC/Mb | % with rCGC |
|---|---|---|---|---|---|
| I (species) | 523 | 122.4 | 2.03 | 1.61 | 10.9% |
| II (genus) | 556 | 157.8 | **2.45** | 1.93 | 24.8% |
| III (family) | 398 | 44.9 | 0.31 | 0.40 | 3.5% |
| IV (order) | 132 | 15.7 | 0.06 | 0.00 | 0.8% |
| V (class) | 79 | 11.7 | 0.09 | 0.09 | 1.3% |
| VI (phylum) | 28 | 2.1 | 4.88 | 0.00 | 35.7% |

Read naively this is a strong result in the **opposite** direction to the hypothesis —
rCGCs concentrated on narrow-host-range plasmids, nearly absent from broad ones, ordinal
trend RR 0.750 per grade step, p = 7e-07.

It does not survive scrutiny:

- **Partly size.** Grades III–VI are smaller plasmids (median 73–96 kb) than grade II
  (182 kb). The depletion shrinks but persists within size bands, so size is not all of it.
- **Mostly pseudo-replication.** Narrow (I–II) vs broad (III–VI), Poisson with log(size):
  RR = 2.44, **p = 3.7e-05 with naive SEs, p = 0.105 clustered on PTU** (95% CI 0.83–7.15).
  The significance was an artifact of counting near-identical plasmids as independent.
- **Grade VI is one observation.** Of its 28 plasmids, 25 are PTU-P1 and they carry all 10
  rCGCs. As independent evidence that is n=1, not n=28.
- **The broad end is unpowered.** Independent PTUs per grade, plasmids ≥ 50 kb: I 66,
  II 42, III 25, **IV 8, V 2, VI 2.** Twelve independent broad-range (IV–VI) PTUs in
  total. *Corrected 2026-12-11 from `reports/analyse4.txt` (now section C of `reports/analyse.txt`),
  the same in run 1 and run 2.
  The earlier 67/42/26/9/3/2 did not sum to twelve.*

The single adequately powered broad contrast — grade III vs grade II, 68 PTUs,
cluster-robust — gives RR = 0.32, p = 0.0486, CI 0.10–0.99. Sitting on the 0.05 boundary
with a CI touching 1.0, that is a hint, not a result.

**Consequence for the project.** The honest conclusion is that exudate-catabolism clusters
are *taxonomically restricted* on plasmids, and that this dataset contains too few
independent broad-host-range plasmid lineages to test transferability either way. Do not
write the "competence is mobile" paper from this data.

This also gives a concrete, motivated reason to do what Zaki already suggested — adding
plasmids from long-read metagenomes. The reason is not "more data"; it is specifically to
raise the number of independent broad-host-range PTUs above the current 12.

## 6. Substrate profiles, full set [solid as descriptions; tests clustered]

Redone 2026-12-09 on all 9,180 scored plasmids (`scripts/substrate_profiles.py`). It
replaces the provisional 265-plasmid Rhizobiales read.

**Unit: the rule hit (protocluster), not the region.** 1,506 regions carry 1,801 hits of
49 distinct rules; 229 regions carry two or more. Two rules in one region are two
catabolic functions. Rule and substrate category come from the protocluster features of
the region GBKs; every rule maps to exactly one category. One row per hit is in
`derived/rcgc_protoclusters.csv`, and per-order shares are in
`derived/substrate_profiles_by_order.csv`.

Whole dataset: Aromatic 27.0%, Amino-acid 24.7%, Organic-acid 23.9%, Carbohydrate 13.7%,
Phytohormone 5.6%, Amine 5.1%. Top rules: `Threonate_Erythronate` 202, `3-Oxoadipate`
140, `Catechol_ortho` 116, `Glutamate_dehydrogenase` 106, `Protocatechuate_ortho` 99,
`D-Lysine_aminoadipate` 84.

By order, as % of rule hits (orders with >= 30 hits). The PTU-weighted share is in
brackets where it moves more than 5 points. In that weighting each plasmid counts
1 / (plasmids of its PTU in that order), so one big PTU cannot set the profile:

| order | hits | plasmids | Aromatic | Amino-acid | Organic-acid | Carbohydrate | Phytohormone | Amine |
|---|---|---|---|---|---|---|---|---|
| Rhizobiales | 855 | 239 | 21.4 (27.6) | 30.2 | 34.4 | 2.6 | 4.2 | 7.3 |
| Burkholderiales | 262 | 60 | 39.3 (49.0) | 17.6 | 11.5 | 17.6 (10.4) | 10.3 | 3.8 |
| Enterobacterales | 99 | 62 | 22.2 (14.0) | 30.3 | 17.2 | 21.2 (28.4) | 7.1 | 2.0 |
| Pseudomonadales | 76 | 27 | **64.5** | 1.3 | 14.5 | 5.3 | 11.8 | 2.6 |
| Sphingomonadales | 75 | 35 | 30.7 | 12.0 | 34.7 | 21.3 | 1.3 | 0.0 |
| Rhodobacterales | 75 | 45 | 30.7 | 26.7 | 18.7 | 9.3 | 6.7 | 8.0 |
| Lactobacillales | 69 | 57 | 8.7 (1.9) | 10.1 | 0.0 | **81.2** | 0.0 | 0.0 |
| Rhodospirillales | 69 | 26 | 30.4 | 24.6 | 14.5 | 18.8 | 8.7 | 2.9 |
| Corynebacteriales | 42 | 16 | 45.2 | 19.0 | 11.9 | 7.1 | 11.9 | 4.8 |

**Composition differs by order.** Binomial GLM at the rule-hit level with a joint Wald
test over orders, SEs clustered on PTU and on species. Aromatic p = 4.6e-06 / 1.8e-07,
Amino-acid 0.0065 / 0.0071, Organic-acid 5.3e-08 / 4.2e-09, Carbohydrate 4.2e-10 /
6.1e-08. Phytohormone (0.24 / 0.091) and Amine (0.46 / 0.17) do not differ. Orders with
zero hits of a category are perfectly separated, so they are dropped from that test and
reported as absent instead. *KOfam check, section 8: the Amino-acid result does not survive
removing the rCGCs KOfam contradicts (p = 0.087, anchor-only 0.15), because it leans on
`D-Lysine_aminoadipate`. The other three hold. Several Rhizobiales top rules below
(`3-Oxoadipate`, `D-Lysine_aminoadipate`, `Tyramine_Dopamine`, `Catechol_ortho`) are
partly other enzymes; section 8 says which.*

**Order signatures that survive both clusterings** (order vs all others, max p shown):
- **Rhizobiales:** organic acids enriched (OR 3.03, p <= 2e-08); carbohydrates depleted
  (OR 0.10, p <= 3e-08).
- **Pseudomonadales:** aromatics (OR 5.20, p <= 5e-08), almost no amino-acid rules
  (1 hit). Top rules are `Catechol_meta` 14, `Naphthalene` 12, `2-Hydroxypentadienoate` 9,
  `Salicylate_1-hydroxylase` 7. That is the meta-cleavage chemistry of the IncP-9
  degradative plasmids (NAH7, pWW0 and kin; see section 2).
- **Lactobacillales:** carbohydrates (OR 46, p <= 5e-06). Mostly `Sucrose_hydrolase` 22,
  `Alpha-Diglucoside_phosphorylase` 13 and `Sucrose_phosphorylase` 9. No organic-acid,
  amine or phytohormone hits at all. *Enterococcus faecium* alone contributes 24 of the 69
  hits.
- **Burkholderiales:** organic acids depleted (OR 0.34, p <= 2e-05). Aromatics are the
  highest raw share after Pseudomonadales (39%, 49% PTU-weighted), but not significant
  against the rest once clustered.

### Rhizobiales, full set

855 rule hits in 709 regions on 239 plasmids. Organic-acid 34.4%, Amino-acid 30.2%,
Aromatic 21.4% (27.6% PTU-weighted), Amine 7.3%, Phytohormone 4.2%, Carbohydrate 2.6%.
**The provisional 265-plasmid shares held to within 1.5 points.**

Top rules: `Threonate_Erythronate` 173, `3-Oxoadipate` 87, `Protocatechuate_ortho` 82,
`D-Lysine_aminoadipate` 74, `Tyramine_Dopamine` 60, `Catechol_ortho` 54, `L-Proline` 50,
`Glutamate_dehydrogenase` 49. Regions by host genus: *Rhizobium* 355, *Sinorhizobium* 251,
*Agrobacterium* 24, *Ensifer* 20, *Neorhizobium* 13.

*Lineage caveat:* three PTUs (Rhi4 155 hits, Rhi1 153, Rhi5 93) carry 47% of the order's
rule hits. PTU weighting raises aromatics by 6 points and lowers amino acids by 5, but
the profile keeps the same character.

The profile reads as root-exudate chemistry rather than generic catabolism. Threonate and
erythronate are plant sugar acids, protocatechuate and catechol are the funnels for
lignin-derived phenolics, and proline and GABA are classic root and nodule compounds.

Complements rather than contradicts the 2023 paper. Zaki found the *biosynthetic* side on
rhizobial plasmids — quorum-sensing AHLs, the osmolyte NAGGN, the siderophore vicibactin,
argued as plant-beneficial traits. We find the *catabolic* side on the same replicons.

### The caution this section adds

rhizoSMASH's rules are catabolic, and catabolic is not the same as rhizosphere. Two of
the three strongest order signatures are not rhizosphere biology: sugar-utilisation
operons on lactic-acid-bacterium plasmids, and pollutant-degradation plasmids from
contaminated-site *Pseudomonas*. Make the rhizosphere reading **rule by rule** (exudate
substrates such as threonate, proline, GABA, protocatechuate), never from the tool's name.
This also links to the queued biodegradation project: the aromatic rules already pick up
classic xenobiotic plasmids.

---

## 7. Run 2: the same analysis on Prokka's gene calls [solid]

Done 2026-12-10 (`docs/PIPELINE.md` stages 1–2). Every plasmid was annotated with Prokka
1.14.6, the annotator the 2023 BGC run used, and rhizoSMASH was rerun on Prokka's genes
(`--genefinding-tool none`). Run 1 had let rhizoSMASH call genes itself with Prodigal.

- **Annotation:** 9,183 of 9,183 plasmids, every GenBank file checked (one record, named
  by accession, length as File S1).
- **Same gene calls as 2023.** Inside the 2023 BGC regions of all 1,029 BGC-carrying
  plasmids, **39,205 of 39,205** of Zaki's Prokka CDS are reproduced exactly: start, stop
  and strand. His regions also hold 99 small ORFs added by antiSMASH's own precursor
  search. They are not Prokka calls and are set aside. rCGCs and BGCs now sit on
  identical gene models.
- **9,168 plasmids scored.** The 15 not scored have no Prokka CDS at all (1.0–15.6 kb),
  so rhizoSMASH has nothing to scan. Run 1 scored 12 of them as zero and failed on the
  other 3 for the same reason. One of them, NZ_CP019465.1 (15.6 kb), contains no adenine
  at all, which suggests a sequence artefact rather than a plasmid.
- **1,507 rCGCs, against 1,506 in run 1.** About 1,800 rule hits match. 13 have core
  coordinates shifted by start-codon choice, and three differ, each traced to one gene
  call (`derived/rcgc_run1_vs_run2.csv`):
  - NC_019309.1 `Trehalose_trehalase`, run 2 only: Prokka chose a start 600 bp upstream,
    which brings the TREH_N domain into the gene.
  - NZ_CP014329.1 `2-Hydroxypentadienoate`, run 2 only: run 1's Prodigal read the
    DmpG aldolase in another frame.
  - NZ_CP014797.1 `Tyramine_Dopamine`, run 1 only: the DAO gene runs off the end of the
    sequence, and Prokka does not call partial genes at sequence ends.
- **Q1–Q3 do not change** (`scripts/run_analyses.sh run2`, unchanged code;
  `scripts/compare_findings.py` -> `derived/run2/findings_run1_vs_run2.csv`):
  - **Q1:** r(rCGC/Mb, BGC/Mb) = 0.070 in both runs, and the median stratum Pearson
    0.027 in both.
  - **Q2:** size elasticity 1.39 in both, and **0 of 30** order-model terms change
    conclusion.
  - **Q3:** no order's substrate share moves by more than 0.021.

  Rerunning run 1 through the same path reproduces `derived/` byte for byte, which is
  the control.

**Run 2 is the primary dataset from here on.** The numbers in sections 1–6 are run 1's and
stand as written, since run 2 matches them to three decimals. Run 1 is the robustness
check.

## 8. Are the rCGC calls the right function? KofamScan [solid as a measurement]

rhizoSMASH calls a cluster from Pfam/TIGRFAM domain rules and never checks the enzyme's
actual function. This is the precision check run 1 never had.

**Method.**
- **KofamScan 1.3.0**, KOfam release of 2026-11-30, prokaryote profiles. It was run on all
  36,910 proteins of the 1,507 run-2 regions; 50.2% receive a KO above KOfam's per-KO
  threshold.
- **The key**, `derived/rule_expected_kos.csv` (`scripts/rule_expected_kos.py`), gives
  each rule two tiers, resolved to KOs through KEGG's `ko_list`:
  - **anchor:** the enzyme the rule itself requires, by EC number;
  - **pathway:** the rest of the pathway.
- **The unit** is an rCGC (region × rule), scored on the genes the rule fired on
  (`scripts/kofam_support.py`), and assigned one of four states:
  - **supported:** the anchor KO is on a core gene;
  - **consistent:** a pathway KO, but no anchor;
  - **contradicted:** the core genes carry KOs, none of them expected for the rule;
  - **silent:** no core gene gets any KO, so there is no evidence either way.

**Result:** of 1,715 curated rCGCs, **1,346 supported (78.5%)**, 68 consistent (4.0%), 87
silent (5.1%) and **214 contradicted (12.5%)**. By rule, with a convention of ≥80%
supported, 50–80% partial and <50% weak: 30 rules are supported (962 rCGCs), 11 partial
(491), 7 weak (262), and 1 uncurated (69). Tables: `derived/rule_kofam_support.csv`, and per
rCGC `derived/rcgc_kofam_support.csv`.

**The contradictions are not noise. They sit in a few rules whose domain matches a whole
enzyme family and cannot tell the substrate apart.** What KOfam says those genes are
instead:

| rule | n | supported | contradicted | what the contradicted ones are |
|---|---|---|---|---|
| `Catechol_ortho` | 112 | 27% | 40% | hydroxyquinol 1,2-dioxygenase (44), chlorocatechol 1,2-dioxygenase, maleylacetate reductase, 2,4-dichlorophenol hydroxylase: chloroaromatic and hydroxyquinol pathways. Still intradiol ring cleavage, but not catechol. 30 of the 45 are in Rhizobiales (21 *Rhizobium*) |
| `3-Oxoadipate` | 140 | 60% | 38% | generic 3-oxoacid CoA-transferase ScoAB (44), acetate CoA-transferase AtoDA (8), rather than PcaIJ |
| `D-Lysine_aminoadipate` | 84 | 30% | 60% | generic D-amino-acid dehydrogenase DadA (34), β-alanine–pyruvate transaminase |
| `Naphthalene` | 17 | 47% | 53% | catechol 2,3-dioxygenase, benzoate dioxygenase: other aromatic ring-hydroxylating systems |
| `Xylan` | 27 | 44% | 41% | β-glucosidase, β-N-acetylhexosaminidase: other glycoside hydrolases |
| `Mannitol` | 8 | 38% | 62% | hexuronate pathway (KdgK, tagaturonate and fructuronate reductases: same Mannitol_dh family) |
| `Polyamine_gama-glutamylation` | 13 | 0% | 100% | KOfam: glutamine synthetase + glutamine amidotransferase. Prokka: glutamate–isopropylamine ligase and PuuD. The two annotators disagree, so this one is **unresolved**, not refuted |

Silent rCGCs are where KOfam's thresholds are strict. They are not evidence against the
rule. `Glutamate_dehydrogenase` (26% silent, 0% contradicted) and `Trehalose_trehalase`
(19% silent, 2% contradicted) are sound.

**`Tyramine_Dopamine` (69 rCGCs, 58 in Rhizobiales) is mostly opine catabolism.** It was
left uncurated because its domains (DAO + OCD) name no tyramine enzyme. KOfam resolves
it:
- **27** carry **octopine oxidase** (OoxB), on *Agrobacterium* Ti plasmids (pTi-SAKURA,
  pAtK84b, several pTi) and *Rhizobium* plasmids;
- **6** carry true tyramine oxidase (K25271/K25272);
- the rest carry alanine dehydrogenase / ornithine cyclodeaminase-family genes.

Opine use is the classic Ti-plasmid trait, so on Rhizobiales plasmids this rule should be
read as opine catabolism, not amine catabolism.

**Do Q1–Q3 survive without the contradicted calls?** The analyses were rerun with the
same code on two filtered counts (`scripts/run_analyses.sh run2_nocontra | run2_anchor`;
keep lists from `kofam_support.py`):
- **no-contra** drops the rCGCs KOfam contradicts; 1,343 regions remain;
- **anchor-only** keeps only anchor-supported rCGCs; 1,178 remain. It is a lower bound:
  it also drops silent calls, and consistent ones such as sucrose-PTS operons where KOfam
  annotates the transporter but not the hydrolase.

| | run 2 | no-contra | anchor-only |
|---|---|---|---|
| Q1 r(rCGC/Mb, BGC/Mb), ≥50 kb | 0.070 | 0.057 | 0.055 |
| Q1 median stratum Pearson | 0.027 | 0.002 | 0.012 |
| Q2 balance Pseudomonadales vs Rhizobiales (p max) | 7.6 (0.003) | 9.2 (0.001) | 10.5 (0.0005) |
| Q2 balance Bacillales | 0.20 (2e-05) | 0.24 (1e-04) | 0.27 (6e-04) |
| Q2 balance Streptomycetales | 0.18 (4e-10) | 0.21 (5e-09) | 0.21 (2e-08) |
| Q2 Pseudomonadales vs Bacillales / vs Streptomycetales | 38x / 41x | 38x / 43x | 39x / 51x |
| rate Bacillales / Enterobacterales / Streptomycetales | 0.22 / 0.36 / 0.46 | 0.26 / 0.44 / 0.54 | 0.29 / 0.48 / 0.52 |
| p max for those three | 1e-06 / 0.003 / 0.006 | 5e-05 / 0.017 / 0.020 | 5e-04 / 0.054 / 0.008 |
| rate Rhodospirillales (p max) | 0.65 (0.039) | 0.70 (0.086) | 0.67 (0.082) |
| rate Xanthomonadales (p max) | 0.11 (0.031) | 0.13 (0.051) | 0.16 (0.072) |
| rate Lactobacillales (p max) | 1.85 (0.020) | 2.24 (0.006) | 1.17 (0.65) |
| balance Micrococcales (p max) | 3.28 (0.043) | 2.85 (0.096) | 2.79 (0.11) |

What this changes:
- **Q1 holds and gets cleaner.** Removing calls KOfam rejects moves the correlation
  closer to zero.
- **The two poles of Q2 hold under both filters.** The Pseudomonadales pole gets
  *stronger*, because removing the misnamed calls takes more from Rhizobiales than from
  Pseudomonadales.
- **Downgraded to [provisional]:**
  - the rCGC-rate deficits of **Rhodospirillales** and **Xanthomonadales**. They sat at
    p ≈ 0.03–0.04 and do not survive removing the contradicted calls;
  - the **Micrococcales** balance, which section 2 already called provisional.
- **Enterobacterales' rate deficit** survives no-contra (p = 0.017) and is borderline in
  the anchor-only lower bound (0.054). *It later failed the size audit (section 13).*
- **Lactobacillales** gets stronger under no-contra and fails only under anchor-only,
  which drops its 21 sucrose-PTS operons as described above.
- **Q3:** the order signatures hold under both filters: Rhizobiales organic-acid-rich and
  carbohydrate-poor, Pseudomonadales aromatic-rich, Lactobacillales carbohydrate-rich,
  Burkholderiales organic-acid-poor. **But the overall test that the Amino-acid share
  differs across orders does not hold** (p = 0.006 -> 0.087 -> 0.15). The Amino-acid
  category leans on `D-Lysine_aminoadipate`, so drop that sentence or caveat it.

**Rule by rule, never from the label.** This extends the caution of section 6:
- for `Catechol_ortho`, `3-Oxoadipate`, `D-Lysine_aminoadipate`, `Naphthalene`, `Xylan`,
  `Mannitol` and `Tyramine_Dopamine`, report what the genes are (the table above), not
  the rule name;
- the 30 supported rules can be named as they are, including `Threonate_Erythronate`
  (202, 98%), `Protocatechuate_ortho` (99, 100%), `L-Proline`, `Phenylacetate`, `GABA_AMV`
  and `Catechol_meta`.

**Pending: five corrections to the key.**
- Three KOs carry no full EC, so the EC-based key missed them:
  - vanB K03863 for `Vanillate`;
  - β-xylosidase K17641 for `Xylan`;
  - tyramine oxidase K25271/K25272 for `Tyramine_Dopamine`.
- Two entries are arguably too broad:
  - the β-oxidation ECs 4.2.1.17 and 1.1.1.35 in `Phenylacetate`'s pathway tier;
  - the biosynthetic arginine decarboxylases K01585/K02626 in the `LysArgOrn` anchor.

Applied together in a scratch copy, they move three rules:
- `Xylan`: weak -> partial;
- `Tyramine_Dopamine`: uncurated -> weak (8.7% tyramine oxidase, 81% contradicted, mostly
  octopine oxidase);
- `LysArgOrn_decarboxylase`: supported -> partial (88% -> 79%).

Rerunning both filtered analyses with them changes **no robust conclusion**. One term
crosses 0.05 back and forth: the Lactobacillales balance, p = 0.068 -> 0.047 under
no-contra.

## 9. Gene-cluster families: BiG-SCAPE [solid: rCGC families cross lineages more often than BGC families; mobility does not explain it]

Q6 asks whether rCGCs form families of homologous clusters across plasmids, and whether
those families spread across hosts. Three runs, 2026-12-10, all BiG-SCAPE 1.1.8 with
`--mode auto --mix --include_singletons`, cutoffs 0.30/0.50/0.70, `--clans-off`, no MIBiG.

### 9a. Feasibility test on full regions: not usable for families

- **Input:** 105 rCGCs in four complete rule groups (`Gentisate` 26, `Xylan` 25,
  `LysArgOrn_decarboxylase` 33, `2-Hydroxypentadienoate` 21). 15 min.
- **Every rCGC is on BiG-SCAPE's no-biosynthetic-genes list, with 0 anchor domains.**
  rhizoSMASH marks core genes `gene_kind="catabolic"`, and BiG-SCAPE looks for
  "biosynthetic".
- **Separation was perfect** (homogeneity 1.00). **Cohesion was poor:** 59–62%
  singletons, against 37% for the 2023 BGCs. The one large family, 18 `LysArgOrn`
  clusters, was 17 copies of the *S. meliloti* pSymB-type plasmid (PTU-Rhi2).
- **Cause:** each region carries 10 kb of flank on either side, and BiG-SCAPE 1.1.8
  compares them along with the core.
- **How the code does this (checked in `bigscape.py`, 2026-12-11; corrects an earlier
  wording).**
  - In `--mode auto`, a pair is compared **globally**, on every Pfam domain in both
    regions, flanks included. This applies to BGCs too.
  - Only pairs touching a contig edge get the "glocal" alignment. That alignment keeps
    its slice only if the slice holds a gene marked biosynthetic in both clusters.
    rCGC core genes are marked `catabolic`, so for rCGCs it always falls back to the
    whole region.
  - The anchor domains are a fixed list of 12 Pfams, which only boost sequence
    similarity: NRPS C/A, KS, terpene synthases, LanC, YcaO and others. Catabolic
    enzymes do not carry them, but neither do most BGC classes. So the lack of anchors
    is not what sets rCGCs apart.
- **Literature (according to PubMed).** BiG-SCAPE 2.0, from the same group (Draisma et
  al. 2026, Nat Commun, [doi:10.1038/s41467-026-68733-5](https://doi.org/10.1038/s41467-026-68733-5)),
  addresses this problem directly:
  - It adds "core gene informed" alignment, defined on "core biosynthetic/catabolic"
    CDSs, to stop comparisons centring on domains "not relevant to the core
    biosynthetic/catabolic regions".
  - It names rhizoSMASH as a supported input.
  - It offers `--record-type proto_core` and `protocluster` working records. Comparing
    proto_cores is the same idea as our trimming, now built into the tool.
  - The original BiG-SCAPE paper (Navarro-Muñoz et al. 2020, Nat Chem Biol,
    [doi:10.1038/s41589-019-0400-9](https://doi.org/10.1038/s41589-019-0400-9))
    describes the global and glocal modes and the anchor-domain weighting.

### 9b. The fix: trim every region to its rule core

`scripts/trim_regions_to_core.py` cuts each region GBK to the span from the first
`proto_core` start to the last `proto_core` end. These are CDS boundaries, so no gene is
cut. It works the same on rhizoSMASH and antiSMASH regions, so **rCGCs and BGCs are
trimmed alike and run with identical settings**:

- rCGCs 26.5 → 6.8 kb, mean 6.3 CDS;
- BGCs 29.7 → 8.8 kb, mean 4.8 CDS;
- 0 skipped.

On the 105-cluster subset, trimming cut singletons from 59% to 40% at c0.30 and 9% at
c0.70. No family mixed two rules.

### 9c. Full set, core-trimmed [solid]

- **Inputs:** 1,507 run-2 rCGCs and 1,560 BGCs from the 2023 Zenodo archive.
- **Runtime:** 31 min each on 6 cores.
- **Dropped:** 6 BGCs whose trimmed core (168–417 bp, 1–2 CDS) has no Pfam domain;
  BiG-SCAPE skips them.
- **Analysis:** `scripts/bigscape_families.py`, report in
  `derived/run2/reports/bigscape_families.txt`.
- **Tables:** `derived/run2/bigscape_{clusters,families,stats}.csv`.

**Unit and outcomes.** The unit is one cluster. Its outcomes are properties of its
family: does the family span ≥ 2 species, genera, taxonomic families, orders, or MOB-suite
plasmid clusters? Cutoff 0.30 is primary.

Two corrections to the host labels:

- **Genus synonyms are folded:** *Ensifer* → *Sinorhizobium*, *Shigella* →
  *Escherichia*. Before the fold, one Phytohormone family counted as "cross-genus" only
  because of *Ensifer*.
- **The taxonomic-family level is added.** Most cross-genus sharing in both types
  happens inside Rhizobiaceae (Rhizobium/Sinorhizobium/Neorhizobium/Agrobacterium),
  where genus boundaries are contested. The taxonomic-family level is immune to that.

**Family structure.**

| | cutoff | families | singletons | in 10+ families |
|---|---|---|---|---|
| rCGC | 0.30 | 531 | 22% | 46% |
| BGC | 0.30 | 645 | 29% | 37% |
| rCGC | 0.50 | 342 | 10% | 54% |
| BGC | 0.50 | 499 | 19% | 46% |

The trimmed rCGC cores are not simpler than BGC cores. They have more distinct Pfam
domain types: median 6 (IQR 2–11) against 3 (1–6).

**S1. Families follow the rules.**
- rCGC: homogeneity 0.99, completeness 0.67, ARI 0.31. In a 999-permutation test,
  p = 0.001, the smallest p it can give; the null mean is 0.00.
- 93% of rCGC families with ≥ 2 members carry a single rule label.
- The BGC equivalents are 0.99 / 0.57 / 0.13 / 94%.

**S2. rCGC families cross lineage boundaries more often than BGC families.**

The test is at cluster level:

    logit(spread) ~ rCGC + mobility + log(Mb) + log(domain types) + order

SEs are clustered on GCF, species, PTU and MOB cluster. A result is robust if p < 0.05
under all four schemes. Family-level tests were also run, but they are only descriptive:
one plasmid (pSymB, say) carries several rCGCs in several families, so families are not
independent.

| c0.30, share of clusters whose family spans ≥ 2 … | rCGC | BGC | OR | max p (4 schemes) | |
|---|---|---|---|---|---|
| species | 60% | 48% | 1.36 | 0.20 | n.s. |
| genera | 34% | 22% | 2.52 | 0.017 | **robust** |
| taxonomic families | 22% | 7% | 6.85 | 0.0032 | **robust** |
| orders | 17% | 4% | 11.3 | 0.014 | **robust** |
| MOB plasmid clusters | 68% | 57% | 1.53 | 0.059 | n.s. |

The shares are raw; their 95% CIs come from a family bootstrap and are in the report.

*Audit, section 11: corrected over the 15 spread tests (5 outcomes x 3 cutoffs), the
taxonomic-family result at c0.30 and all five c0.50 results survive Holm. Cross-genus and
cross-order at c0.30 survive FDR (BH 0.03) but not Holm. Lead with the taxonomic-family
level.*

- **c0.50:** robust. Genera OR 2.77, max p 0.00041; taxonomic families OR 3.48,
  max p 0.00015.
- **c0.70:** genera not significant (OR 1.33, max p 0.34). At this cutoff families
  merge until both types reach about 70% cross-genus. Taxonomic families still
  robust (OR 1.88, max p 0.027).
- **Adding log(family size):** changes nothing (genera OR 2.66, taxonomic families 6.91).
- **KofamScan sensitivity:** rCGC regions outside the keep list are dropped and family
  properties recomputed. The genus, taxonomic-family and order results stay robust in
  both sets:
  - no-contradicted, 1,343 rCGCs: genera OR 2.68, taxonomic families 7.03, orders 11.4;
  - anchor-only, 1,178 rCGCs: 2.94 / 7.42 / 12.8.
  
  Reports: `derived/run2_{nocontra,anchor}/reports/bigscape_families.txt`.

**S3. Mobility does not explain it.** Within rCGCs, cross-genus sharing is not linked
to plasmid mobility (adjusted as above, plus order):
- conjugative vs non-mobilizable: OR 1.29, max p 0.42;
- mobilizable: OR 1.25, max p 0.56.

The same holds at c0.50 and c0.70, and in both KofamScan sets. For BGCs, mobilizable
reaches OR 3.27, but max p is 0.086: not robust. The pooled type × mobility interactions
are not robust either. This agrees with section 10: rCGCs are mobile in potential, not
enriched, and the families do not follow the mobility class. Most large families mix all
three classes (figure 5).

**S4. Substrate categories differ.** Share of single-category rCGCs in cross-genus
families:

| Organic-acid | Amino-acid | Aromatic | Carbohydrate | Amine | Phytohormone |
|---|---|---|---|---|---|
| 71% (n 290) | 48% (344) | 24% (344) | 18% (227) | 8% (52) | 4% (70) |

- **Joint Wald test** (adjusted for log Mb and domain types): χ² 30.0 on 5 df,
  max p 1.5e-5 over the four schemes. Holds in both KofamScan sets
  (max p 7.4e-5 and 0.001).
- **CIs are wide.** Organic-acid runs 46–86%, because a few large families carry it.

The largest cross-lineage families:
- `3-Oxoadipate`: 33 members, 11 genera, 6 orders; a second family has 54 members and
  5 genera;
- `Glutamate_dehydrogenase`: 31, 9 genera, 7 orders;
- `GABA_AMV`: 15, 8 genera, 4 orders;
- `Threonate_Erythronate`: 26, 4 genera.

**What this does and does not say.**
- **Not transfer.** A shared BiG-SCAPE family means similar domain content and
  sequence. That is not proof of horizontal transfer, which needs phylogenetic
  incongruence.
- **Possibly housekeeping.** Some cross-order families, glutamate dehydrogenase and
  glutamine synthetase, may be widespread housekeeping-like enzymes rather than mobile
  catabolic modules.
- **Contradicted rules among the top families.** `3-Oxoadipate` is one of the
  KofamScan-contradicted rules (ScoAB instead of PcaIJ). The anchor-only result shows
  the spread finding does not depend on those calls.
- **Anchor asymmetry.** BGCs still get BiG-SCAPE's biosynthetic anchor weighting and
  rCGCs cannot. Up-weighting shared core domains should, if anything, merge BGC families
  more readily, which works against the finding. Not verified.

**Figures** (`figures/`, each png + svg + the plotted numbers as csv):
1. `bigscape_family_sizes`: family-size distribution, rCGC vs BGC, by cutoff;
2. `bigscape_spread`: S2, shares with bootstrap CIs and the four-scheme ORs;
3. `bigscape_mobility`: S3;
4. `bigscape_categories`: S4;
5. `bigscape_rcgc_network`: the 60 rCGC families with ≥ 5 members (840 rCGCs, 56%),
   nodes coloured by plasmid mobility.

## 10. Do rCGCs sit on plasmids that can move? MOB-suite [solid: no enrichment]

The part of the founding thesis this dataset can test (section 5 showed the host-range
version cannot be tested).

**Method.**
- MOB-suite 3.1.9 `mob_typer --multi` on all 9,183 plasmids. All were typed, none
  failed; it took about 4 h at 4 parallel (`scripts/run_mobsuite_batches.py`,
  `scripts/mobsuite_summary.py` -> `derived/mobsuite_typing.csv`).
- Multi mode was checked against single mode on test plasmids and gives the same calls.
  The exception is host range: single mode skips the cluster-based host range, a
  type-check bug on the Mash distance.

**Mobility classes.**
- **2,273 conjugative (24.8%), 2,558 mobilizable (27.9%), 4,352 non-mobilizable
  (47.4%).**
- Conjugative share by order:
  - high: Xanthomonadales 59%, Enterobacterales 47%, Burkholderiales 43%, Rhizobiales
    42%;
  - low: Clostridiales 7%, Corynebacteriales 6%;
  - Spirochaetales: 0%, all 100% non-mobilizable.
- **Of the 1,507 rCGCs, 802 (53%) sit on plasmids predicted to transfer**: 28% conjugative,
  25% mobilizable. For BGCs the figure is 58%.

**A third lineage label.**
- MOB-suite gives every plasmid a primary cluster: 4,193 clusters overall, and 1,414
  among the 3,380 plasmids of the models.
- 85% of plasmids have a Mash-distance-0 hit in MOB-suite's reference set, i.e. they are
  in it (RefSeq), so most cluster IDs are the database's own.
- MOB clusters are finer than PTUs: only 130 of 274 PTUs fall in a single MOB cluster.
- **Every term of section 2 that is robust under PTU and species clustering is also robust
  under MOB clustering** (`order_models_clustered.py`, block E). That includes both poles,
  the rate deficits, Lactobacillales, and the Micrococcales balance (p = 0.042).
- Run comparisons now require all three schemes. They give the same conclusions as
  sections 7–8.

**Q5 models.** `scripts/mobility_models.py`, with the rules of section 2: plasmids ≥ 50 kb,
orders n ≥ 40, Poisson QMLE with log(Mb) free and order fixed effects, SEs clustered on
PTU / species / MOB cluster. The reference class is non-mobilizable. Run 2:

| model | class | RR | p PTU | p species | p MOB | robust |
|---|---|---|---|---|---|---|
| A rCGC rate | conjugative | **0.75** | 0.042 | 0.0013 | 0.0092 | yes |
| A rCGC rate | mobilizable | 0.97 | 0.75 | 0.68 | 0.69 | no |
| B BGC rate (negative control) | conjugative | 0.97 | 0.85 | 0.78 | 0.81 | no |
| B BGC rate | mobilizable | 0.89 | 0.45 | 0.41 | 0.37 | no |
| C rCGC:BGC balance | conjugative | 0.78 | 0.19 | 0.028 | 0.19 | **no** |
| C rCGC:BGC balance | mobilizable | 1.10 | 0.57 | 0.55 | 0.51 | no |

On the conjugative deficit:
- The same deficit appears in **run 1 (0.75)** and in **no-contra (0.74)**, without
  plasmids > 1 Mb (0.66), and with size bands (0.70). All of these are robust.
- Within single orders the direction is the same (Rhizobiales 0.79, Burkholderiales 0.84,
  Enterobacterales 0.48, Rhodobacterales 0.41), but none is robust on its own.

**Part of the deficit is the transfer machinery's own footprint.** A conjugative
plasmid spends roughly 20–40 kb on relaxase and mating-pair genes, so at equal total
size it has less room for anything else. Here is model A refit with that much subtracted
from conjugative plasmids' size, the population unchanged:

| transfer region discounted | rCGC RR, conjugative | p PTU / species / MOB |
|---|---|---|
| none | 0.75 | 0.042 / 0.0013 / 0.0092 |
| 20 kb | 0.81 | 0.15 / 0.025 / 0.057 |
| 30 kb | 0.85 | 0.25 / 0.078 / 0.13 |
| 40 kb | 0.88 | 0.39 / 0.20 / 0.25 |

*Corrected 2026-12-12: this section used to say "mostly". On the log scale, discounting 20,
30 and 40 kb explains 28%, 42% and 57% of the deficit, so "partly" is what the data
support.*

The balance model does not depend on this adjustment, because both rCGCs and BGCs sit
on the same replicon. It stays at 0.77–0.78 and is significant only under species
clustering.

**Verdict.**
- **rCGCs are not enriched on mobile plasmids.** Mobilizable plasmids carry them at the
  same rate as non-mobilizable ones.
- Conjugative plasmids carry fewer per Mb, but that does not survive Holm (section 11b),
  part of it is the space their transfer genes take, and their rCGC:BGC balance does not
  differ robustly.
- For the founding thesis, the way to say it is **"mobile in potential, not enriched"**:
  just over half of plasmid rCGCs sit on plasmids that can transfer, by self-transfer or
  mobilisation. Nothing suggests catabolic clusters are preferentially placed on mobile
  plasmids.
- Labelled [provisional]: the conjugative deficit as a biological effect, beyond the
  transfer region.

## 11. Correctness audit, 2026-12-11

Two scripts check the analysis rather than extend it. Reports are in `derived/audit/`.

### 11a. Do the numbers come from the data? Yes

`scripts/audit_raw_counts.py` recounts from the raw tool outputs, not from `derived/`.
It finds **0 mismatches** against these figures:
- rCGCs: 1,507 (run 2) and 1,506 (run 1); 9,168 and 9,180 plasmids scored;
- per-plasmid rCGC counts: 0 plasmids differ from `derived/run2/`;
- BGCs: 1,560, each per-plasmid count equal to File S2's;
- MOB-suite: 2,273 / 2,558 / 4,352 from the raw `mobtyper_results.txt`;
- 802 rCGCs on transferable plasmids, 58% of BGCs;
- 0 rCGCs under 10 kb.

**Reproduction.** Rerunning the whole run-2 chain (`analyse*`, `order_models_clustered`,
`substrate_profiles`, `mobility_models`, `bigscape_families`) into a scratch folder gives
**byte-identical tables**: the 6 run-2 result tables and the 3 BiG-SCAPE tables. (Two more
files compared identical, but they were copied-in inputs.)

**Code review.** No errors found in:
- the stacked balance model, which already fits a separate size slope per cluster type
  (`rcgc_x_log_mb`). That matters, because BGC/Mb falls with size while rCGC/Mb rises;
- the cluster-level BiG-SCAPE test;
- the mobility models.

### 11b. Are the p-values as strong as stated? Mostly; four terms are not

*Superseded in part by section 13: this audit did not test the size model. Rows marked
"section 13" changed there.*

`scripts/audit_statistics.py` makes three checks the scripts did not.

**Multiple testing.** Each table is a family of tests. Holm (family-wise) and
Benjamini-Hochberg (FDR) are applied to the largest p over the clustering schemes.

| claim | p max | Holm | verdict |
|---|---|---|---|
| balance: Streptomycetales / Bacillales / Pseudomonadales vs Rhizobiales | 5e-10 / 3e-4 / 0.003 | 7e-09 / 0.003 / 0.028 | **holds** |
| all five pole contrasts (e.g. Pseudomonadales vs Bacillales 38x) | ≤ 0.004 | ≤ 0.004 | **holds** |
| rate: Bacillales / Enterobacterales lower | 1e-06 / 0.003 | 2e-05 / 0.040 | Bacillales **holds**; Enterobacterales **lost** (section 13) |
| rate: Streptomycetales lower | 0.006 | 0.07 | FDR only (BH 0.028); **lost** (section 13) |
| rate: Lactobacillales higher | 0.020 | 0.20 | **lost** here; depends on the size model (section 13) |
| rate: Xanthomonadales, Rhodospirillales lower | 0.031, 0.048 | 0.28, 0.38 | **lost** (already provisional, section 8) |
| balance: Micrococcales | 0.043 | 0.39 | **lost** (already provisional) |
| Q5: conjugative rCGC deficit | 0.042 | 0.25 | **lost** (already provisional) |
| Q6: rCGC families cross taxonomic families, c0.30 | 0.003 | 0.034 | **holds** |
| Q6: cross genus / cross order, c0.30 | 0.017 / 0.014 | 0.14 / 0.13 | FDR only (BH 0.03) |
| Q6: all five spread outcomes at c0.50 | ≤ 0.003 | ≤ 0.034 | **holds** |

**Few clusters.** Sandwich SEs are too small when a term rests on few clusters; for
example, Xanthomonadales has 9 host species. The check is a species-level pairs
bootstrap, stratified by order, with 1,999 refits.
- **Every term that is significant by p is also significant by the bootstrap CI.** No
  claim is an artefact of the sandwich.
- Xanthomonadales is fragile: 34% of resamples contain no rCGC at all.
- Three terms are significant by bootstrap only (Sphingomonadales rate; Lactobacillales
  and Rhodobacterales balance). They are not claimed.

**Q1 as an estimate [withdrawn 2026-12-12, see section 13].** "Independent" was resting on near-zero correlations with no
interval. Fitted as a model (Poisson QMLE, genus FE, size deciles, three clusterings):

| at equal size, within genus | RR | 95% CI (species) | p PTU / species / MOB |
|---|---|---|---|
| rCGC count, plasmid carries ≥ 1 BGC | **1.65** | 1.29–2.11 | 0.0008 / 8e-05 / 0.0003 |
| BGC count, plasmid carries ≥ 1 rCGC | 1.02 | 0.75–1.37 | 0.93 / 0.91 / 0.93 |
| any rCGC vs any BGC (presence, symmetric OR) | 1.66 | 1.04–2.65 | 0.16 / 0.032 / 0.11 |

- *Wrong, corrected in section 13:* this bullet used to say the association "is not a size
  artefact" and survives cubic size. With cubic size it is 1.40 and not significant. With
  the ten size groups it also holds without plasmids > 1 Mb (1.48) and
  without Rhizobiales (1.87). Within single orders it varies (Burkholderiales 3.4,
  Rhodobacterales 0.53), and none is robust alone.
- It is **one-directional**: rCGC presence does not predict BGC count, and the presence
  OR is not robust.

**Q1 as it now stands:** the wording at the top of section 1. The estimate in this table
reproduces, but it does not measure what it was said to measure.

## 12. Exopolysaccharide clusters: epsSMASH (Q7) [solid as a census; no robust link to rCGCs or mobility]

Phase 2, the second tool Zaki named. Run 2026-12-11.

**Method.**
- epsSMASH 2.0.0beta (on antiSMASH 8.dev) on the Prokka GenBanks, so EPS clusters, rCGCs
  and the 2023 BGCs sit on the same gene calls. Options: `--genefinding-tool none
  --minimal`, strictness loose (`scripts/run_smash_one.sh eps`).
- Loose is the superset. Each hit is labelled strict, relaxed or loose from its rule's
  file. No strict rule has a looser superior, so the strict calls are those of a strict
  run.
- `scripts/eps_collect.py` builds the tables; `scripts/eps_analysis.py` runs the tests.
  Output is in `derived/eps/`: `eps_counts.csv`, `eps_protoclusters.csv`,
  `eps_models.csv`, and the reports `eps_collect.txt` and `eps_analysis.txt`.
- **9,168 of 9,183 plasmids scored**, the same 9,168 as run 2. The 15 failures are
  plasmids on which Prokka called no CDS, so epsSMASH reports "all records skipped". 14
  are 1.0–4.6 kb; NZ_CP019465.1 is 15.6 kb. All 15 were checked.
- Two tiers: **all** (every rule) and **strict** (named, characterised EPS types). A
  claim must hold in both.
- Statistics follow section 4: Holm on the largest p over PTU, species and MOB
  clustering, within each family of tests.
- Section 7 of the script reruns the tests without plasmids > 1 Mb. *Corrected 2026-12-12:*
  losing significance in that subset was read as "a megaplasmid effect". That needs a test
  of the difference, which is in section 13.

**Census.**

| tier | regions | plasmids carrying one | per Mb |
|---|---|---|---|
| all | 497 | 305 (3.3%) | 0.54 |
| relaxed and strict | 204 | 153 (1.7%) | 0.22 |
| strict | 125 | 101 (1.1%) | 0.14 |
| *for comparison: rCGC / BGC* | *1,507 / 1,560* | *679 / 1,029* | *1.64 / 1.70* |

- There are 503 rule hits:
  - **296 loose**, nearly all generic Wzy-pathway calls (`putative_wzy_dependent` 169,
    `_NO_OPX` 111). Read them as "possible EPS", not as a named type.
  - 79 relaxed, mostly curdlan-like (72).
  - 128 strict: galactoglucan 29, fructansucrase 20, succinoglycan 19, PNAG-pga 17,
    type-3 cellulose 16, alpha-glucansucrase 10, and others.
- The 2023 antiSMASH run found one saccharide BGC, so this is a gene set the earlier
  analysis did not see.

**Positive control: passes.**
- Succinoglycan is called on all 15 *S. meliloti* replicons named pSymB, and on three
  others of 1.62–1.70 Mb (pSINMEB02, pSmeSM11d, pRmeGR4d). Galactoglucan, curdlan-like
  and Wzy calls come with it.
- It is called on none of the 15 named pSymA (14 over 1 Mb, plus NZ_CP021819.1 at 0.89 Mb;
  the control list in derived/eps/eps_analysis.txt prints only plasmids over 1 Mb).
  Rechecked 11 December 2026.
- According to PubMed, Finan et al. 2001 report that pSymB carries two known, distinct
  EPS synthesis gene clusters and devotes 14% of its sequence to polysaccharide synthesis
  ([doi:10.1073/pnas.161294698](https://doi.org/10.1073/pnas.161294698)).

**Size: concentrated on megaplasmids.**
- Under 10 kb there is one call. The smallest plasmid with a call is 8.8 kb, or 17.5 kb
  for strict calls.
- Per Mb, the rate is 0.25 at 50–200 kb, 0.41 at 200 kb–1 Mb, and 1.36 above 1 Mb.
- 74% of plasmids > 1 Mb carry an EPS region.
- Size elasticity is 1.48 (1.25–1.71) for all calls and 1.72 (1.17–2.27) for strict,
  against 1.39 for rCGCs.
- **The 115 plasmids > 1 Mb (1.3% of plasmids, 21% of Mb) hold 259 of 497 EPS regions
  (52%) and 79 of 125 strict ones (63%).**

**Orders (plasmids ≥ 50 kb, orders n ≥ 40, vs Rhizobiales at equal size).**
- Rhizobiales leads: 1.19 EPS/Mb, and 31% of its plasmids carry one.
- **Enterobacterales and Bacillales carry fewer [solid, all tier]:**
  - Enterobacterales RR 0.15 (0.06–0.39), Holm 0.001;
  - Bacillales RR 0.13 (0.04–0.46), Holm 0.035;
  - both hold without plasmids > 1 Mb: 0.11 and 0.12, Holm ≤ 0.031;
  - both hold under all three size models (section 13): 0.09-0.15 and 0.10-0.13, Holm
    ≤ 0.035.
- Corynebacteriales (0.05, Holm 0.043) rests on one call and fails without plasmids
  > 1 Mb.
- Burkholderiales (0.43) is significant before correction only; with a curved size term it
  is 0.35 (Holm ≤ 0.005), so it depends on the size model.
- The strict tier cannot test the low orders. Bacillales and Corynebacteriales have no
  strict calls, and Enterobacterales is 0.24 (0.06–1.04), not significant. The direction
  agrees.
- **Strict Pseudomonadales 6.2x (Holm 0.038) is one cluster type in one lineage, not an
  order trait.** It also fails once size may curve (3.2x, Holm 0.55). All 9 calls are
  fructansucrase on *P. syringae*-group plasmids, 6 of them
  in PTU-Pse12.
- **Rhizobiales' named EPS clusters are on its megaplasmids.** Without plasmids > 1 Mb,
  Rhizobiales has 5 strict regions on 123 Mb. Rhodospirillales (6.5x) and Pseudomonadales
  (7.3x) then beat it at the strict tier. The Rhodospirillales calls are galactoglucan
  and cellulose on 0.65–0.93 Mb *Azospirillum* replicons, plus one *Kozakia* plasmid.

**Same DNA as rCGCs or BGCs? No.**
- 1.4% of EPS cores overlap an rCGC core (1.6% strict).
- At most 4.8% overlap a 2023 BGC region. This is an upper bound, because BGC regions
  include flanks.
- The few overlaps are Sucrose_levan-detour 2, Threonate_Erythronate 2, GABA_AMV 2,
  Anthranilate 1 and Catechol_ortho 1. EPS clusters are a physically separate gene set.

**Do EPS clusters travel with rCGCs? No robust link [corrected 2026-12-12].**

The model is the same as Q1's (section 11b): Poisson QMLE, genus FE and size deciles,
plasmids ≥ 50 kb, three clusterings.

| at equal size, within genus | ≥ 50 kb | 50 kb – 1 Mb |
|---|---|---|
| rCGC count, plasmid carries ≥ 1 EPS region, all tier | 1.66 (1.26–2.19), Holm 0.002 | 1.20 (0.89–1.63), p 0.42 |
| same, strict tier | 1.73 (1.34–2.24), Holm 0.0002 | 1.18 (0.81–1.74), p 0.39 |
| EPS count, plasmid carries ≥ 1 rCGC, all tier | 1.96 (1.02–3.78), p 0.045, uncorrected only | 1.67 (0.95–2.94), p 0.11 |

- **The 1.66 is leftover plasmid size, as in Q1.** The ten size groups are too coarse
  (section 13). With size as a smooth curve it is 1.24 (0.93–1.65) for all calls and 1.13
  (0.80–1.59) for strict ones, neither significant.
- **It was wrong to call it a megaplasmid effect.** The ratio of the link above 1 Mb to the
  link below is 1.02 (0.54–1.92): no sign of a difference, though the interval is wide.
- EPS and BGCs: BGC count is higher on strict-EPS plasmids (1.39, p 0.02), but not after
  Holm.

**Mobility (plasmids ≥ 50 kb, order FE, log Mb free).**
- 50% of EPS regions sit on transferable plasmids, and 66% of strict ones (rCGC 53%, BGC
  58%).
- **Mobilizable excess: mainly above 1 Mb [not robust].**
  - In the main model, mobilizable plasmids carry 1.55x (1.19–2.03, Holm 0.02); strict
    2.60x (Holm 0.0004).
  - But 130 of the 162 EPS regions on mobilizable plasmids (49 of 58 strict) are on
    plasmids > 1 Mb. MOB-suite calls 34 of the 112 megaplasmids in the model mobilizable.
  - At 50 kb–1 Mb the excess vanishes: 0.73 (0.43–1.25) all tier, 0.88 (0.30–2.61)
    strict.
  - *Section 13:* for all calls the excess is twice as strong above 1 Mb as below (ratio
    2.01, 1.10–3.69, p 0.024), and it fails Holm once size may curve (0.056 and 0.052). For
    strict calls it holds in all three size models (2.2–2.6x), but the test of a difference
    at 1 Mb has no power (1.90, 0.58–6.27). So it fails the both-tiers rule and is unproven
    below 1 Mb.
- **Conjugative deficit, all tier only [provisional].**
  - Main model: 0.35 (0.19–0.66), Holm 0.007. Discounting 30 kb of transfer region gives
    0.39.
  - It holds at 50 kb–1 Mb (0.26, 0.15–0.45, Holm 0.0004) and within Rhizobiales at
    50 kb–1 Mb (0.17, 0.07–0.39, Holm 0.024).
  - At the strict tier it is 0.48 (0.20–1.17) and 0.63 below 1 Mb, neither significant.
  - So it fails the both-tiers rule. It may describe the generic Wzy calls only.
- A strict Rhizobiales-only mobilizable term (11.6x) rests on 2 calls and fails Holm. Not
  claimed.

**Verdict.**
- **EPS clusters are rare on plasmids** and sit apart from rCGCs and BGCs.
  - 3.3% of plasmids carry one; 1.1% carry a named type.
  - The all-tier rate is a third of the rCGC rate; the strict rate is a twelfth.
- **Half sit on 115 megaplasmids.** Rhizobiales leads, and its named EPS clusters are
  almost all on pSymB-type replicons.
- **Enterobacterales and Bacillales carry fewer** at equal size.
- **No robust association with rCGC content or with mobility.** No mobility term holds at
  both tiers under all three size models.
- **For the paper:** Q7 is a description of where plasmid EPS clusters are, with a
  validated positive control. It is not a new association. Say "EPS clusters ride on
  megaplasmids", not "EPS travels with catabolism".

## 13. Size-control audit, 2026-12-12

**Why.** Section 11 showed that every number reproduces and that the p-values survive or
fail Holm. It did not ask whether the models control plasmid size well enough. The
co-occurrence models (rCGC with BGC, rCGC with EPS) did not, and the order-rate models fit
clearly better once size may curve.

**What was done.** `scripts/audit_size_control.py` refits every size-adjusted claim on run 2
under several size models. Output: `derived/audit/size_control.csv` (289 estimates) and
`audit_size_control.txt`. Refits under the original size models reproduce 13 published
estimates to within 0.6%.

**New rule.** A size-adjusted claim holds only if Holm < 0.05 (largest p over the
clusterings) under **all three** size models: log size as a straight line, as a quadratic
curve and as a 6-df spline.

### 13a. The rCGC-BGC coupling (Q1) is withdrawn

rCGC count on plasmids that carry a BGC, genus FE, plasmids ≥ 50 kb, n = 2,966. CIs are the
widest of the three clusterings:

| size model, worst fit first | RR (95% CI) | p max | QAIC above best | without shared DNA | p max |
|---|---|---|---|---|---|
| 10 size groups (reported 2026-12-11) | 1.65 (1.23–2.20) | 0.00079 | 169 | 1.31 (1.02–1.68) | 0.036 |
| 20 size groups | 1.47 (1.07–2.01) | 0.017 | 79 | 1.22 (0.94–1.58) | 0.133 |
| straight line | 1.44 (1.02–2.05) | 0.040 | 23 | 1.15 (0.82–1.61) | 0.427 |
| 8-df spline | 1.40 (1.00–1.96) | 0.048 | 14 | 1.14 (0.82–1.58) | 0.431 |
| 6-df spline | 1.41 (1.00–1.98) | 0.050 | 10 | 1.14 (0.82–1.58) | 0.438 |
| cubic | 1.40 (1.00–1.98) | 0.052 | 7 | 1.14 (0.83–1.58) | 0.423 |
| 4-df spline | 1.41 (1.00–1.98) | 0.051 | 7 | 1.14 (0.83–1.58) | 0.422 |
| quadratic | 1.40 (1.00–1.97) | 0.053 | 6 | 1.15 (0.83–1.58) | 0.407 |
| 10 groups plus a line | 1.38 (1.00–1.91) | 0.051 | 0 | 1.14 (0.84–1.54) | 0.389 |

- Nine size models were fitted; four give p < 0.05. The ten size groups fit worst of the
  nine (QAIC 169 above the best).
- **Why ten groups leak.** The largest group spans 0.45–2.66 Mb. Inside it the 254 plasmids
  with a BGC have a median of 0.82 Mb and the 43 without one 0.58 Mb. The model compared
  larger plasmids with smaller ones and read the difference as a link.
- **Shared DNA.** 85 rCGC regions overlap a BGC region. They are one stretch of DNA counted
  as both types. Removing them from both sides takes the ratio to about 1.14.
- **The reverse** (BGC count given an rCGC) is 0.85–1.02 in every model, never significant;
  0.88 (0.58–1.35) with the spline.
- With all clusters the estimate stays near 1.4 and its interval only just reaches 1, so a
  modest positive link remains possible. Without shared DNA little of it is left. Across
  both directions the intervals run from 0.58 to 2.0. This is "no robust association", not
  proof of independence.

### 13b. The other claims

| claim | line / quadratic / spline | Holm, worst of 3 | verdict |
|---|---|---|---|
| Q2 balance: Pseudomonadales high, Bacillales and Streptomycetales low | 7.6–7.8; 0.20; 0.18–0.19 | 0.028 | **holds** |
| Q2 poles: Pseudomonadales vs Streptomycetales / Bacillales / Enterobacterales | 41–42x / 38–39x / 7.2–7.8x | 0.006 | **holds** |
| Q2 rate: Bacillales lower | 0.22 / 0.22 / 0.22 | 2e-05 | **holds** |
| Q2 rate: Enterobacterales lower | 0.36 / 0.43 / 0.45 | 0.23 | **withdrawn as robust**; 0.040 with the line only |
| Q2 rate: Lactobacillales higher | 1.85 / 2.38 / 2.37 | 0.20 | **depends on the size model**; 0.001 with a curve |
| Q2 rate: Streptomycetales lower | 0.46 / 0.47 / 0.48 | 0.23 | **lost**; BH also ≥ 0.06 with a curve |
| Q5: conjugative rCGC deficit | 0.75 / 0.75 / 0.75 | 0.25 | lost to Holm before, and still |
| Q6: rCGC families cross taxonomic families, c0.30 | 6.85 / 6.84 / 7.00 | 0.034 | **holds** |
| Q6: all five spread outcomes, c0.50 | | 0.034 | **holds** |
| Q7: Enterobacterales, Bacillales fewer EPS (all calls) | 0.15 / 0.09 / 0.10; 0.13 / 0.10 / 0.11 | 0.035 | **holds** |
| Q7: rCGCs go with EPS (1.66x with ten groups) | 1.12 / 1.24 / 1.23 | p 0.14 or more | **withdrawn** |
| Q7: mobilizable plasmids carry more EPS | 1.55 / 1.40 / 1.39 (strict 2.60 / 2.26 / 2.23) | 0.056 (strict 0.002) | fails the both-tiers rule |
| Q7: conjugative plasmids carry less EPS | 0.35 / 0.36 / 0.36 (strict 0.48 / 0.51 / 0.47) | 0.006 (strict 0.13) | provisional, as before |

For the order rates the quadratic fits much better than the line used until now (QAIC 41
lower), so the curve is the one to report.

**Not redone under the new rule:** run 1 and the detection tools, KofamScan excepted. The
KofamScan-filtered sets are in 13f.

### 13c. Literature on Q1

According to PubMed, searched by keyword on 2026-12-12. No paper was found that tests
whether catabolic and biosynthetic clusters occur together on plasmids. bioRxiv and Google
Scholar were not searched.

| paper | what it shows | bearing on Q1 |
|---|---|---|
| Maddamsetti et al. 2025, Nat Commun ([doi:10.1038/s41467-025-61205-2](https://doi.org/10.1038/s41467-025-61205-2)) | 12,006 plasmids: metabolic genes rise with plasmid length, with chromosome-like scaling above about 500 kb | supports size as the common driver |
| Saati-Santamaría 2023, Microbiol Spectr ([doi:10.1128/spectrum.01523-23](https://doi.org/10.1128/spectrum.01523-23)) | BGC content rises with plasmid size, mostly in actinobacteria | same |
| Konstantinidis & Tiedje 2004, PNAS ([doi:10.1073/pnas.0308653100](https://doi.org/10.1073/pnas.0308653100)); abstract only read | large genomes are enriched in secondary-metabolism genes | same |
| Li et al. 2025, Nat Commun ([doi:10.1038/s41467-025-63526-8](https://doi.org/10.1038/s41467-025-63526-8)) | *Burkholderia* rCGC profiles differ by replicon type | BGCs not compared |
| Schlatter & Kinkel 2015, BMC Evol Biol ([doi:10.1186/s12862-015-0470-6](https://doi.org/10.1186/s12862-015-0470-6)) | 263 soil *Streptomyces*: strains that inhibit more competitors use fewer carbon sources (ρ = −0.16, p 0.008) | **a weak trade-off**, in whole strains and phenotypes, not plasmid gene clusters. A reviewer may raise it, so cite it |

### 13d. Figures

No figure contains simulated or hand-entered data. How that was checked on 2026-12-12:
- `scripts/check_figures.py` rebuilds every column of every figure table from `derived/`,
  with its own Holm correction and bootstraps. All 22 tables match.
- The checker was tested too. One cell was changed in each of the 165 columns in turn, and
  all 165 changes were caught. (Its first version missed 69, so it was extended.)
- The 18 saved images are pixel-identical to a fresh redraw from the same tables.
- The deck builder runs the checker and refuses to build on a mismatch.

### 13e. Known plasmids: four of five come out as published

Five plasmids whose gene content is published, compared with our run 2 calls (2026-12-12).
`scripts/make_brief_deck.py` asserts these numbers before it builds the short deck.

| plasmid | published | our calls | |
|---|---|---|---|
| pWW0, *P. putida* (NC_003350.1) | toluene and xylene degradation ([Greated 2002](https://doi.org/10.1046/j.1462-2920.2002.00305.x)) | 1 rCGC, 0 BGCs; KofamScan supports the catechol call and rejects the naphthalene call | match |
| pSLA2-L, *S. rochei* (NC_004808.2) | three quarters is secondary metabolism ([Mochizuki 2003](https://doi.org/10.1046/j.1365-2958.2003.03523.x)) | 0 rCGCs, 1 BGC region over 88% of the plasmid | match |
| pCER270, *B. cereus* (NC_010924.1) | cereulide NRPS ([Kalbhenn 2022](https://doi.org/10.3390/ijms231911479)) | 0 rCGCs, 1 BGC, type NRPS | match |
| pSymB, *S. meliloti* (15 copies) | protocatechuate and exopolysaccharide clusters ([Finan 2001](https://doi.org/10.1073/pnas.161294698)) | both on 15 of 15 | match |
| pRL8, *R. leguminosarum* (NC_008383.1) | homoserine use, induced by pea root exudate ([Vanderlinde 2014](https://doi.org/10.1111/1462-2920.12196)) | 0 rCGCs | **missed** |

The miss is a limit of the tool: none of rhizoSMASH 0.3.1's 59 rules covers homoserine. "No
rCGC" therefore means "none of the 59 rules", not "no catabolism", and the paper should say
so. Five hand-picked plasmids are a sanity check, not an estimate of sensitivity.

### 13f. KofamScan rerun, and the claims on the filtered sets

**The rerun reproduces exactly.** KofamScan was run again from scratch on 2026-12-12 on the
same 36,910 proteins (`work/kofam/run2_rerun_20261212/`). The output is byte-identical to the
2026-12-10 one (1,208,168 rows, 19,796 hits above threshold, md5 8132a1c9…), and so are the
four tables `kofam_support.py` derives from it. This shows the step is repeatable. It is not
new evidence that the calls are right: same database, same thresholds, same key.

**Every size-adjusted claim was then refitted on both filtered sets**
(`derived/audit/size_control_run2_nocontra.csv`, `..._run2_anchor.csv`). Worst Holm value
of the three size models:

| | run 2 (1,507) | no-contra (1,343) | anchor-only (1,178) |
|---|---|---|---|
| Q2 balance, three orders | 0.028 | 0.015 | 0.039 |
| Q2 poles, three contrasts | 0.006 | 0.006 | 0.005 |
| Q2 rate, Bacillales lower | 2e-05 | 6e-04 | 0.006 |
| Q6 across taxonomic families, c0.30 | 0.034 | 0.036 | 0.047 |
| Q6 all five outcomes, c0.50 | 0.034 | 0.013 | 0.007 |
| Q1 coupling, quadratic (single test) | 1.40, p 0.053 | 1.31, p 0.13 | 1.27, p 0.26 |
| Q1 coupling, shared DNA removed from both | 1.15, p 0.41 | 1.12, p 0.53 | 1.06, p 0.80 |
| Q5 conjugative rCGC deficit | 0.75, 0.25 | 0.74, 0.20 | **0.63, 0.043** |
| Q7 rCGCs go with EPS, quadratic (single test) | 1.24, p 0.14 | 1.31, p 0.08 | 1.52, p 0.040 (line: p 0.12) |

- **All 13 rCGC claims that hold in the full set hold in both filtered sets**, and the Q1
  coupling gets weaker, not stronger.
- **The conjugative deficit passes in anchor-only.** (Holm given as 6p, the most it can be.) It
  fails with all calls and with no-contra, so it stays provisional. Anchor-only drops calls
  KofamScan cannot score as well as wrong ones, and with 30 kb of transfer genes discounted
  p is 0.056. Report it as a possible deficit. No set shows enrichment.
- **EPS and rCGCs:** anchor-only reaches 0.05 with a curve but not with a line, so it still
  fails the rule.
- Corynebacteriales' rate also passes in anchor-only alone (Holm 0.033). Not claimed.

---

## Withdrawn claims

Recorded so they are not re-cited from chat logs.

**[withdrawn 2026-12-12] "Plasmids with a BGC carry 1.65x more rCGCs at equal size."** The
number reproduces, but the ten size groups left size in the comparison. See section 13a.

**[withdrawn 2026-12-12] "Enterobacterales have a robustly lower rCGC rate than
Rhizobiales."** Holds only with log size as a straight line. Their lower EPS rate, and the
Pseudomonadales vs Enterobacterales balance, do hold. See section 13b.

**[withdrawn 2026-12-12] "The EPS-rCGC link is a megaplasmid effect."** There is no robust
link to explain, and no sign that it differs above 1 Mb. See sections 12 and 13b.

**[withdrawn] "Enterobacterales lead at 4.00 rCGC/Mb."** From a 32-plasmid trial sampled by
taking the two *largest* plasmids per order. With r(size, rCGC) = +0.85 that construction
manufactures its own result. The full census puts Enterobacterales near the bottom at
0.52 rCGC/Mb. A stratified sample must be random *within* strata.

**[withdrawn, then reinstated] "Pseudomonadales carry rCGCs but few BGCs."** Withdrawn for
the sampling fault above; **supported** by the full census — see section 2. rCGC/Mb 2.06
vs BGC/Mb 0.33 across 143 plasmids, the highest catabolic/biosynthetic ratio of any order.

**[withdrawn 2026-12-09] "Pseudomonadales, Corynebacteriales and Clostridiales have lower
rCGC rates than Rhizobiales."** From the old NB model (log-Mb offset, naive SEs): RR 0.70
(p = 0.035), 0.53 (p = 0.0003), 0.49 (p = 0.01). With size as a free covariate and SEs
clustered on PTU or species, they become 1.34, 0.69 and 0.77, all p > 0.2. The offset had
penalised orders with small plasmids. See section 2.

**[withdrawn] "Spirochaetales zero for both is the right biological null."** The original
four were all under 185 kb, where most plasmids score zero regardless of taxon. The full
census does show Spirochaetales at 0.00 rCGC/Mb across 64 plasmids >=50 kb — but so are
Thiotrichales and Vibrionales, so it is not specifically about *Borrelia*.

## Baseline from the 2023 BGC data, for reference [solid]

Recomputed from File S1 + S2, all 9,183 plasmids, 917.4 Mb, 1,560 BGCs:

| order | n | Mb | BGCs | BGC/Mb | % with BGC |
|---|---|---|---|---|---|
| Rhizobiales | 484 | 242.3 | 499 | 2.06 | **60.3%** |
| Streptomycetales | 85 | 14.2 | 72 | **5.07** | 34.1% |
| Bacillales | 1129 | 73.3 | 198 | 2.70 | 13.2% |
| Enterobacterales | 2365 | 188.8 | 168 | 0.89 | 6.7% |
| Spirochaetales | 918 | 18.3 | 2 | 0.11 | 0.2% |
| all | 9183 | 917.4 | 1560 | 1.70 | — |

Rhizobiales plasmids average ~500 kb against ~100 kb overall, so their headline 60% is
largely a size effect — per Mb they sit below Streptomycetales and Bacillales.
