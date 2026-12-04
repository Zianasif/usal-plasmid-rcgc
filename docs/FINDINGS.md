# Findings

Status as of 2026-12-04. Rhizobiales (484 plasmids) complete; full 9,183 running.

Each claim below is marked **[solid]**, **[provisional]** or **[withdrawn]**. Keep those
labels honest — they are the point of this file.

---

## The central result [solid]

**rCGC and BGC density are independent once plasmid size is removed.**

All 484 Rhizobiales plasmids, 242.3 Mb. rhizoSMASH 0.3.1 against the 2023 antiSMASH calls
on the identical replicons: **709 rCGCs (2.93/Mb)** vs **499 BGCs (2.06/Mb)**.

For plasmids >=50 kb (n=413):

| correlation | value | reading |
|---|---|---|
| r(size, rCGC) | **+0.859** | size dominates the raw counts |
| r(rCGC, BGC) | +0.409 | looks correlated |
| **r(rCGC/Mb, BGC/Mb)** | **-0.046** | size removed, nothing remains |

The apparent association between the two cluster types is *entirely* plasmid size.
Normalise and it is statistical zero. rhizoSMASH measures a separate axis of plasmid
function, not a restatement of the 2023 result.

This is also the answer to Zaki's emailed question — "Why did you ask for antiSMASH output
from 2023? If you will use another tool, this paper should not focus on antiSMASH at all,
right?" The old output is the negative control, and without it this result cannot be
stated.

## The two signals run opposite with size [solid]

| size band | n | rCGC/Mb | BGC/Mb |
|---|---|---|---|
| <50 kb | 71 | **0.00** | 4.36 |
| 50–200 kb | 90 | 1.82 | 4.22 |
| 200 kb–1 Mb | 247 | 2.69 | 2.63 |
| >1 Mb | 76 | **3.29** | **1.27** |

rCGC density climbs monotonically with plasmid size; BGC density falls monotonically; they
cross over. The crossover sits between the two largest bands, where both cluster types are
comfortably detectable, so it is not a detection-floor artifact.

Also: rCGCs are more numerous (709 vs 499) but on fewer plasmids (49.4% vs 60.3% of
Rhizobiales plasmids). When a plasmid carries rCGCs it tends to carry several.

## The detection floor is rule-specific, and informative [solid]

**0 of 71** Rhizobiales plasmids under 50 kb carry an rCGC — but **6 of them carry BGCs.**

So this is not a general limit on finding clusters in small plasmids. rhizoSMASH's rules
need 3–5 co-located genes plus 10 kb flanks; a compact BGC can fit on a small plasmid, an
rCGC essentially cannot. That is a genuine asymmetry between the two biologies as well as
a methods constraint.

Design consequence: **the dataset's median plasmid is 37.7 kb**, so over half of the 9,183
cannot score an rCGC whatever they contain. Compare orders *within size bands*, never
pooled, and say this out loud in the manuscript.

## Statistics [solid]

Counts are zero-inflated and overdispersed: **51% zeros, variance/mean = 2.93**.
Use negative binomial regression with `log(size)` as an offset. Not t-tests. Not Poisson.

## Rhizobiales substrate profile [provisional]

265-plasmid read, to be redone on the full set.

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
are plant sugar acids; protocatechuate and catechol are the funnels for lignin-derived
phenolics; proline and GABA are classic root and nodule compounds.

This complements rather than contradicts the 2023 paper. Zaki found the *biosynthetic*
side on rhizobial plasmids — quorum-sensing AHLs, the osmolyte NAGGN, the siderophore
vicibactin, all argued as plant-beneficial traits. We find the *catabolic* side on the same
replicons: the machinery to consume what the root secretes.

## Known limitation: Rhizobiales cannot test wide mobility [solid]

| host range grade | n | with rCGC | rCGC/Mb |
|---|---|---|---|
| I (species only) | 30 | 28 | 2.77 |
| II (crosses genus) | 176 | 103 | **3.19** |
| no PTU | 277 | 108 | 2.69 |

There are **no grade III–VI Rhizobiales plasmids at all**. Within this order only
genus-level mobility can be shown, and grade II > grade I is two points on a six-point
scale — suggestive, not evidence.

The mobility argument the paper rests on therefore *requires* the full dataset. The orders
carrying grade III–VI plasmids are Enterobacterales (69.7% PTU coverage),
Xanthomonadales (64.8%) and Campylobacterales (52.2%).

---

## Withdrawn claims

Recorded so they are not re-cited from chat logs or earlier notes.

**[withdrawn] "Enterobacterales lead at 4.00 rCGC/Mb."** From a 32-plasmid trial where the
sample was built by taking the two *largest* plasmids per order plus two random. Given
r(size, rCGC) = +0.86 and the <50 kb floor, that construction manufactures the differences
it then reports. A stratified sample must be random *within* strata; sorting by size and
taking the top is a selection, not a sample.

**[withdrawn] "Pseudomonadales carry rCGCs but zero BGCs."** Overstated twice: the rCGC
figure rested on two hand-picked large plasmids, and across all 349 Pseudomonadales
plasmids the BGC rate is not zero but 8 BGCs / 0.38 per Mb. Still a reasonable hypothesis
to test on the full run — Zaki's paper dismisses Pseudomonas plasmids as near-empty
(2 BGCs across 109 plasmids), so showing them loaded with catabolic clusters would turn a
negative result in his work into a positive one here. Not established.

**[withdrawn] "Spirochaetales zero for both is the right biological null."** All four
sampled were under 185 kb, and most plasmids in that size band score zero regardless of
taxon. Consistent with size alone; says nothing about *Borrelia*.

## Baseline from the 2023 data, for reference [solid]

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
largely a size effect — per Mb they sit below Streptomycetales and Bacillales. This is the
objection a reviewer raises first, and it is why every rate here is per Mb.
