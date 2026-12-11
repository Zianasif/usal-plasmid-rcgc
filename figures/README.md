# Figures

`fig_*` files are drawn by `scripts/make_figures.py` from `derived/` (run 2). Each comes as png (300 dpi), svg (editable text) and the csv it plots. The script checks its Holm verdicts against `derived/audit/audit_statistics.txt` and stops if they differ. `scripts/make_progress_deck.py` puts these images into the deck, so run `make_figures.py` first.

| File | Shows | Convention borrowed |
|---|---|---|
| fig_size_bands | rCGCs and BGCs per Mb in five size bands, 95% CI from a bootstrap over host species | per-Mb density with error bars: Li et al. 2025, Fig 3b |
| fig_order_forest | rCGC rate and rCGC:BGC balance by order, rate ratios vs Rhizobiales; CI is the widest of the PTU, species and MOB clusterings; filled marker = Holm p < 0.05 | none of the three papers shows model estimates; forest plot added |
| fig_substrate_matrix | share of each order's rule hits by substrate class (dot area), orders grouped by class, rule hits in the margin | dot matrix by taxon: Li et al. 2025, Fig 2a |
| fig_kofam_rules | KofamScan state (supported, consistent, silent, contradicted) for each rule with ≥ 20 calls | added |
| fig_family_spread | share of rCGCs and BGCs whose family spans two or more species, genera, families, orders and MOB clusters, at BiG-SCAPE cutoffs 0.30, 0.50 and 0.70; Holm and FDR over 15 tests | cross-taxon share by rank: Redondo-Salvo et al. 2020, Fig 2a |
| fig_network_host_order_top / _all | rCGC families of ≥ 5 members, nodes coloured by host order: the nine largest families (top) and all 60 (all) | networks coloured by host taxonomy: Saati-Santamaría 2023, Fig 3a; Redondo-Salvo et al. 2020, Figs 1 and 3 |
| fig_mobility_forest | conjugative and mobilizable vs non-mobilizable rate ratios: main models, sensitivity analyses, single orders | forest plot added |
| fig_eps_megaplasmids | epsSMASH (FINDINGS 12): rCGC co-occurrence and mobility rate ratios on plasmids ≥ 50 kb, and again without plasmids > 1 Mb; read from derived/eps/eps_models.csv | forest plot added; monochrome, fill = Holm |

Colours were checked with the dataviz palette validator (CVD and normal-vision separation, contrast against white):

- rCGC #B02A40 and BGC #3B78B8: a lighter step of the template claret, plus a blue.
- Host orders #6A4CE2, #D9A21B and #00A383. Amber is below 3:1 contrast, so every host order is also named in the legend.
- Grey means "other" and carries no identity.

Sources (read on PubMed Central, 2026-12-11):
- Li Y, et al. Nat Commun 2025;16:8400. https://doi.org/10.1038/s41467-025-63526-8
- Saati-Santamaría Z. Microbiol Spectr 2023;11:e0152323. https://doi.org/10.1128/spectrum.01523-23
- Redondo-Salvo S, et al. Nat Commun 2020;11:3602. https://doi.org/10.1038/s41467-020-17278-2

The older `bigscape_*` figures (Dec 10) are kept. `bigscape_rcgc_network.png` colours the same families by plasmid mobility.
