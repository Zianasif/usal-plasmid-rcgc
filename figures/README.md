# Figures

`fig_*` files are drawn from `derived/` (run 2) by `scripts/make_figures.py` (matplotlib) and `scripts/make_figures.R` (ggplot2, env `rplots`). Each comes as png (300 dpi), svg (editable text) and the csv it plots; some have a second csv for a second panel.

**No figure holds simulated or hand-entered data.** Three checks enforce it: `make_figures.py` compares its Holm verdicts with `derived/audit/audit_statistics.txt`; `make_figures.R` reads each finished plot back and compares it with its table; `scripts/check_figures.py` rebuilds every column of every csv from `derived/`. All three stop on a mismatch. `scripts/make_progress_deck.py` runs the last one before it builds the deck.

Order: `audit_size_control.py`, `make_figures.py`, `make_figures.R`, `check_figures.py`, `make_progress_deck.py`.

| File | Shows | Convention borrowed |
|---|---|---|
| fig_size_bands | rCGCs and BGCs per Mb in five size bands, 95% CI from a bootstrap over host species | per-Mb density with error bars: Li et al. 2025, Fig 3b |
| fig_order_forest | rCGC rate and rCGC:BGC balance by order, rate ratios vs Rhizobiales; CI is the widest of the PTU, species and MOB clusterings; filled marker = Holm p < 0.05 under all three size models | none of the three papers shows model estimates; forest plot added |
| fig_substrate_matrix | share of each order's rule hits by substrate class (dot area), orders grouped by class, rule hits in the margin | dot matrix by taxon: Li et al. 2025, Fig 2a |
| fig_kofam_rules | KofamScan state (supported, consistent, silent, contradicted) for each rule with ≥ 20 calls | added |
| fig_family_spread | share of rCGCs and BGCs whose family spans two or more species, genera, families, orders and MOB clusters, at BiG-SCAPE cutoffs 0.30, 0.50 and 0.70; Holm and FDR over 15 tests | cross-taxon share by rank: Redondo-Salvo et al. 2020, Fig 2a |
| fig_network_host_order_top / _all | rCGC families of ≥ 5 members, nodes coloured by host order: the nine largest families (top) and all 60 (all) | networks coloured by host taxonomy: Saati-Santamaría 2023, Fig 3a; Redondo-Salvo et al. 2020, Figs 1 and 3 |
| fig_mobility_forest | conjugative and mobilizable vs non-mobilizable rate ratios: main models, sensitivity analyses, single orders | forest plot added |
| fig_eps_megaplasmids | epsSMASH (FINDINGS 12): rCGC co-occurrence and mobility rate ratios on plasmids ≥ 50 kb, and again without plasmids > 1 Mb; read from derived/eps/eps_models.csv | forest plot added; monochrome, fill = Holm. No longer in the deck: `fig_eps_size` replaces it, because the rCGC link is leftover size and not a megaplasmid effect (FINDINGS 13) |
| fig_carriage_by_size | plasmids per size group, and the share carrying an rCGC, a BGC or an EPS cluster; 95% CI from a bootstrap over host species | ggplot2 |
| fig_order_map | raw rCGCs per Mb against BGCs per Mb for 17 orders; circle area is the DNA scanned | ggplot2 |
| fig_size_leak | why ten size groups are too coarse: size gap between plasmids with and without a BGC in each decile, and the 297 plasmids of the largest decile. Points are jittered vertically only; the csv holds the true counts | ggplot2 |
| fig_size_ladder | the rCGC–BGC association under nine size models, with and without shared DNA, and in reverse | ggplot2 |
| fig_claims_size_models | ten claims, each under three size models | ggplot2 |
| fig_mobility_share | share of plasmids, DNA, BGCs and rCGCs by mobility class; conjugative rate ratio as transfer DNA is discounted | ggplot2 |
| fig_hostrange_lineages | rCGCs per Mb for each plasmid lineage (PTU), by host-range grade | ggplot2 |
| fig_eps_size | share of each cluster type on the 115 plasmids > 1 Mb; the EPS–rCGC link under five size models | ggplot2 |
| fig_checks | rCGCs per plasmid with two gene callers; KofamScan verdicts | ggplot2 |

Colours were checked with the dataviz palette validator (CVD and normal-vision separation, contrast against white):

- rCGC #B02A40, BGC #3B78B8 and EPS #B7791F: a lighter step of the template claret, a blue and an ochre.
- Host orders #6A4CE2, #D9A21B and #00A383. Amber is below 3:1 contrast, so every host order is also named in the legend.
- Grey means "other" and carries no identity.

Sources (read on PubMed Central, 2026-12-11):
- Li Y, et al. Nat Commun 2025;16:8400. https://doi.org/10.1038/s41467-025-63526-8
- Saati-Santamaría Z. Microbiol Spectr 2023;11:e0152323. https://doi.org/10.1128/spectrum.01523-23
- Redondo-Salvo S, et al. Nat Commun 2020;11:3602. https://doi.org/10.1038/s41467-020-17278-2

The older `bigscape_*` figures (Dec 10) are kept. `bigscape_rcgc_network.png` colours the same families by plasmid mobility.
