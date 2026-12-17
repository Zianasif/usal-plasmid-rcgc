# Figures

There are seven figures. `scripts/make_figures.py` (matplotlib) and `scripts/make_figures.R` (ggplot2, env `rplots`) draw them from `derived/` (run 2). Each one comes as png (300 dpi), svg (editable text) and the csv it plots, and two of them have a second csv for their second panel.

**No figure holds simulated or hand-entered data.** Two checks enforce it: `make_figures.R` reads each finished plot back and compares it with its table; `scripts/check_figures.py` rebuilds every column of every csv from `derived/`. Both stop on a mismatch. `scripts/make_brief_deck.py` runs the checker before it builds the deck.

Order: `audit_size_control.py`, `make_figures.py`, `make_figures.R`, `check_figures.py`, `make_brief_deck.py`.

| # | File | Shows | Convention borrowed |
|---|---|---|---|
| 1 | fig_carriage_by_size | plasmids per size group, and the share carrying an rCGC, a BGC or an EPS cluster; 95% CI from a bootstrap over host species | ggplot2 |
| 2 | fig_order_map | raw rCGCs per Mb against BGCs per Mb for 17 orders; circle area is the DNA scanned | ggplot2 |
| 3 | fig_substrate_matrix | share of each order's rule hits by substrate class (dot area), orders grouped by class, rule hits in the margin | dot matrix by taxon: Li et al. 2025, Fig 2a |
| 4 | fig_family_spread | share of rCGCs and BGCs whose family spans two or more species, genera, families, orders and MOB clusters, at BiG-SCAPE cutoffs 0.30, 0.50 and 0.70; Holm and FDR over 15 tests | cross-taxon share by rank: Redondo-Salvo et al. 2020, Fig 2a |
| 5 | fig_size_ladder | the rCGC–BGC association under nine size models, with and without shared DNA, and in reverse | ggplot2 |
| 6 | fig_mobility_share (+ `_transfer.csv`) | share of plasmids, DNA, BGCs and rCGCs by mobility class; conjugative rate ratio as transfer DNA is discounted | ggplot2 |
| 7 | fig_eps_size (+ `_models.csv`) | share of each cluster type on the 115 plasmids > 1 Mb; the EPS–rCGC link under five size models | ggplot2 |

On a fresh clone, run `scripts/audit_size_control.py` first. `make_figures.R` needs what it writes, `derived/audit/size_control.csv` (plotted in figures 5, 6b and 7b), and that file is not in git.

Colours were checked with the dataviz palette validator (CVD and normal-vision separation, contrast against white):

- rCGC #B02A40, BGC #3B78B8 and EPS #B7791F: a lighter step of the template claret, a blue and an ochre.
- Grey means "other" and carries no identity.

Sources (read on PubMed Central, 2026-12-11):
- Li Y, et al. Nat Commun 2025;16:8400. https://doi.org/10.1038/s41467-025-63526-8
- Redondo-Salvo S, et al. Nat Commun 2020;11:3602. https://doi.org/10.1038/s41467-020-17278-2
