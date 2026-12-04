# Findings

Full dataset complete: **9,180 of 9,183 plasmids scored**, 1,506 rCGCs. 2026-12-04.

Three plasmids failed (1,016 / 1,055 / 1,109 bp — rhizoSMASH reported "all records
skipped", no genes callable). 56 other sub-1.2 kb plasmids succeeded, so it is specific to
those three. They sit far below the 50 kb rCGC floor and cannot carry a cluster; treating
them as zero changes nothing. Recorded, not silently dropped.

Headline totals: **1,506 rCGCs (1.64/Mb) vs 1,560 BGCs (1.70/Mb)**. 678 plasmids (7.4%)
carry at least one rCGC; 1,029 (11.2%) carry at least one BGC.

Every claim is labelled **[solid]**, **[provisional]**, **[not answerable]** or
**[withdrawn]**. Keep the labels honest — that is the point of this file.

---

## 1. rCGC and BGC density are independent [solid]

The core result, and it is what makes this a new paper rather than a restatement.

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

Two opposite poles, ~28x apart: *Pseudomonas* plasmids are catabolism-loaded and
biosynthesis-poor; *Streptomyces* and *Bacillus* plasmids are the reverse. This is a
cleaner organising result than anything about Rhizobiales, and it is only visible because
both cluster types were measured on the same replicons.

Negative binomial, log(Mb) offset, reference Rhizobiales (n=3,380) — rate ratios for rCGC:
Bacillales 0.13 (p=1e-22), Enterobacterales 0.18 (p=3e-54), Xanthomonadales 0.05
(p=0.003), Streptomycetales 0.38 (p=0.0002), Rhodospirillales 0.57 (p=4e-05),
Corynebacteriales 0.53 (p=0.0003), Clostridiales 0.49 (p=0.01), Pseudomonadales 0.70
(p=0.035). Not distinguishable from Rhizobiales: Burkholderiales, Sphingomonadales,
Lactobacillales, Micrococcales, Rhodobacterales. Zero rCGCs observed and therefore
excluded: Spirochaetales, Thiotrichales, Vibrionales.

*Caveat on that model:* the fitted overdispersion went to the boundary (alpha = 0.000),
so its standard errors are not fully trustworthy. The large effects are too big to be
artifacts, but quote the rate table rather than the p-values, and refit with
cluster-robust SEs on PTU before publishing any of them.

**Pseudomonadales reinstated.** This claim was withdrawn earlier for bad sampling; the
full census supports it. Zaki's paper dismisses Pseudomonas plasmids as near-empty
(2 BGCs across 109 plasmids). They are not empty — they carry catabolic clusters at
6x their biosynthetic rate. A negative result in his work becomes a positive one here.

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
  Rhizobiales). Negative binomial with log(size) offset, not t-tests, not Poisson.
- rCGC/Mb rises **super-linearly** with size, so a fixed log-Mb offset under-corrects.
  Fit log(size) as a free covariate, or stratify.
- **Cluster standard errors on PTU.** 73% of plasmids sit in PTUs of 10 or more
  near-identical members (PTU-I1 alone has 101). Treating them as independent inflates
  significance badly — see section 5 for a claim that dies this way.
- Use rule **core** coordinates, not region spans, for coverage: only 24% of summed span
  is core, the rest is flanking padding. Zaki's Figure 2 legend flags the same trap for BGCs.

## 5. The mobility question is NOT answerable with this dataset [not answerable]

This was the project's thesis — that rCGCs ride on mobile plasmids, so rhizosphere
competence is transferable. The dataset cannot settle it, and the way it fails is instructive.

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
- **The broad end is unpowered.** Independent PTUs per grade: I 67, II 42, III 26,
  **IV 9, V 3, VI 2.** Twelve independent broad-range PTUs in total.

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

## 6. Rhizobiales substrate profile [provisional]

265-plasmid read; redo across the full set.

| category | share |
|---|---|
| Organic-acid | 33.6% |
| Amino-acid | 28.8% |
| Aromatic | 20.8% |
| Amine | 8.3% |
| Phytohormone | 4.8% |
| Carbohydrate | 3.8% |

Top rules: `Threonate_Erythronate` (82), `3-Oxoadipate` (39), `Protocatechuate_ortho` (37),
`D-Lysine_aminoadipate` (35), `Tyramine_Dopamine` (33), `Catechol_ortho` (25),
`L-Proline` (23), `GABA_AMV` (14). Hosts: *Rhizobium* 209, *Sinorhizobium* 134,
*Agrobacterium* 29.

Reads as root-exudate chemistry rather than generic catabolism: threonate and erythronate
are plant sugar acids, protocatechuate and catechol are the funnels for lignin-derived
phenolics, proline and GABA are classic root and nodule compounds.

Complements rather than contradicts the 2023 paper. Zaki found the *biosynthetic* side on
rhizobial plasmids — quorum-sensing AHLs, the osmolyte NAGGN, the siderophore vicibactin,
argued as plant-beneficial traits. We find the *catabolic* side on the same replicons.

---

## Withdrawn claims

Recorded so they are not re-cited from chat logs.

**[withdrawn] "Enterobacterales lead at 4.00 rCGC/Mb."** From a 32-plasmid trial sampled by
taking the two *largest* plasmids per order. With r(size, rCGC) = +0.85 that construction
manufactures its own result. The full census puts Enterobacterales near the bottom at
0.52 rCGC/Mb. A stratified sample must be random *within* strata.

**[withdrawn, then reinstated] "Pseudomonadales carry rCGCs but few BGCs."** Withdrawn for
the sampling fault above; **supported** by the full census — see section 2. rCGC/Mb 2.06
vs BGC/Mb 0.33 across 143 plasmids, the highest catabolic/biosynthetic ratio of any order.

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
