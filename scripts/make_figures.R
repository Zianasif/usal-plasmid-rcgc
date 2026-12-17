#!/usr/bin/env Rscript
# The ggplot2 figures: carriage by size, orders, the size ladder, mobility and EPS.
#
#   ~/micromamba/envs/rplots/bin/Rscript scripts/make_figures.R
#
# Companion to make_figures.py (same Calibri, same colours). Every value is read from
# derived/ (run 2) or from derived/audit/size_control.csv (scripts/audit_size_control.py);
# none is typed in. Each figure is written to figures/ as png (300 dpi), svg and the csv it
# plots. Before saving, drawn() reads the built plot back and stops if a drawn value differs
# from the table. scripts/check_figures.py then recomputes every csv independently, in Python.
#
# Colours: rCGC #B02A40, BGC #3B78B8, EPS #B7791F (validated together for colour-vision
# deficiency and contrast). Greys carry no identity.
suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork); library(ggrepel)
})
options(readr.show_col_types = FALSE, dplyr.summarise.inform = FALSE)
root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)[1])), ".."))
D <- function(...) file.path(root, "derived", ...)
OUT <- Sys.getenv("USAL_FIG_OUT", file.path(root, "figures"))
set.seed(20261212)
NBOOT <- 1999

win <- "/mnt/c/Windows/Fonts/"
font <- "sans"
if (file.exists(paste0(win, "calibri.ttf"))) {
  systemfonts::register_font("CalibriWin", paste0(win, "calibri.ttf"), paste0(win, "calibrib.ttf"),
                             paste0(win, "calibrii.ttf"), paste0(win, "calibriz.ttf"))
  font <- "CalibriWin"
}
INK <- "#222222"; GREY <- "#666666"; RULE <- "#BFBFBF"; GRID <- "#E3E3E3"; NEUTRAL <- "#A6A6A6"
COL <- c(rCGC = "#B02A40", BGC = "#3B78B8", EPS = "#B7791F")
pt <- function(x) x / .pt                                       # text size given in points
theme_set(theme_minimal(base_family = font, base_size = 11) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = INK, size = 10),
  axis.title = element_text(size = 10.5), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = GRID, linewidth = 0.3), plot.title.position = "plot",
  plot.title = element_text(face = "bold", size = 11.5, margin = margin(b = 4)),
  plot.subtitle = element_text(size = 9.5, colour = GREY, margin = margin(b = 4)),
  legend.position = "top", legend.justification = "left", legend.title = element_blank(),
  legend.text = element_text(size = 10), legend.margin = margin(0, 0, 0, 0), legend.key.height = unit(11, "pt"),
  strip.text = element_text(face = "bold", size = 11, hjust = 0), plot.margin = margin(3, 6, 3, 3)))

save_fig <- function(p, name, w, h, table) {
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 300, device = ragg::agg_png, bg = "white")
  svg <- file.path(OUT, paste0(name, ".svg"))
  ggsave(svg, p, width = w, height = h, device = svglite::svglite, bg = "white")
  writeLines(gsub("CalibriWin", "Calibri", readLines(svg)), svg)
  write_csv(table |> mutate(across(where(is.double), \(x) signif(x, 6))), file.path(OUT, paste0(name, ".csv")))
  cat("wrote figures/", name, ".{png,svg,csv}\n", sep = "")
}
# what ggplot drew in one layer must be what the table says
drawn <- function(p, layer, aes, want, log = FALSE) {
  got <- layer_data(p, layer)[[aes]]
  if (log) got <- 10^got
  stopifnot(length(got) == length(want), isTRUE(all.equal(sort(as.numeric(got)), sort(as.numeric(want)), tolerance = 1e-6)))
}
one <- function() geom_vline(xintercept = 1, colour = GREY, linewidth = 0.45, linetype = "42")
no_y <- theme(panel.grid.major.y = element_blank())
bare <- theme(panel.grid.major = element_blank(), axis.text.x = element_blank())

# ------------------------------------------------------------------ data
cnt <- read_csv(D("run2", "rcgc_counts_full.csv"), guess_max = 10000) |> filter(!is.na(n_rcgc)) |>
  left_join(read_csv(D("mobsuite_typing.csv")) |> select(accession, predicted_mobility), by = "accession") |>
  left_join(read_csv(D("eps", "eps_counts.csv"), guess_max = 10000) |> select(accession, n_eps_loose, n_eps_strict), by = "accession") |>
  mutate(mb = size_bp / 1e6)
stopifnot(nrow(cnt) == 9168, sum(cnt$n_rcgc) == 1507, sum(cnt$n_bgc) == 1560, sum(cnt$n_eps_loose) == 497)
big <- cnt |> filter(size_bp >= 50e3) |> group_by(order) |> filter(n() >= 40) |> ungroup()
sc <- read_csv(D("audit", "size_control.csv"), guess_max = 1000)
stopifnot(nrow(big) == 3563)

# ================================================================== 1. carriage rises with size
fig_carriage <- function() {
  br <- c(0, 5, 10, 20, 35, 50, 75, 100, 150, 250, 500, 1000, 3000) * 1e3
  lab <- c("<5", "5-10", "10-20", "20-35", "35-50", "50-75", "75-100", "100-150", "150-250", "250-500", "500 kb-1 Mb", ">1 Mb")
  d <- cnt |> mutate(bin = cut(size_bp, br, labels = lab, right = FALSE))
  t <- d |> pivot_longer(c(n_rcgc, n_bgc, n_eps_loose), names_to = "k", values_to = "n") |>
    mutate(type = recode(k, n_rcgc = "rCGC", n_bgc = "BGC", n_eps_loose = "EPS")) |>
    group_by(bin, type) |> summarise(plasmids = n(), carrying = sum(n > 0), share = 100 * mean(n > 0)) |> ungroup()
  ci <- lapply(split(d, d$bin), function(b) {                    # bootstrap over host species
    g <- b |> group_by(species) |> summarise(m = n(), rCGC = sum(n_rcgc > 0), BGC = sum(n_bgc > 0), EPS = sum(n_eps_loose > 0))
    w <- rmultinom(NBOOT, nrow(g), rep(1, nrow(g)))
    bind_rows(lapply(c("rCGC", "BGC", "EPS"), function(x) {
      q <- quantile(100 * colSums(w * g[[x]]) / colSums(w * g$m), c(.025, .975), names = FALSE)
      tibble(bin = b$bin[1], type = x, lo = q[1], hi = q[2])
    }))
  }) |> bind_rows()
  t <- left_join(t, ci, by = c("bin", "type"))
  n <- t |> filter(type == "rCGC")
  top <- ggplot(n, aes(bin, plasmids)) + geom_col(width = 0.62, fill = NEUTRAL) +
    geom_text(aes(label = format(plasmids, big.mark = ",", trim = TRUE)), vjust = -0.4, size = pt(9), family = font, colour = INK) +
    scale_y_continuous(expand = expansion(c(0, 0.25))) + scale_x_discrete(expand = expansion(add = c(0.6, 1.75))) +
    labs(x = NULL, y = NULL, title = "a  Plasmids in each size group") + bare + theme(axis.text.y = element_blank())
  end <- t |> filter(bin == ">1 Mb") |> mutate(y = share + c(BGC = -3.5, EPS = 0, rCGC = 4)[type])
  bot <- ggplot(t, aes(bin, share, colour = type, group = type)) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.6, alpha = 0.6, position = position_dodge(0.25)) +
    geom_line(linewidth = 0.8, position = position_dodge(0.25)) +
    geom_point(size = 2.6, position = position_dodge(0.25)) +
    geom_text(data = end, aes(y = y, label = sprintf("%s %.0f%%", type, share)), colour = INK, family = font, size = pt(10),
              nudge_x = 0.28, hjust = 0, show.legend = FALSE) +
    scale_colour_manual(values = COL, breaks = c("rCGC", "BGC", "EPS"), labels = c("rCGC (catabolic)", "BGC (biosynthetic)", "EPS")) +
    scale_x_discrete(expand = expansion(add = c(0.6, 1.75))) + scale_y_continuous(labels = \(x) paste0(x, "%"), limits = c(0, NA)) +
    labs(x = "Plasmid size, kb unless marked", y = NULL, title = "b  Share carrying at least one cluster") +
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(size = 9, angle = 30, hjust = 1))
  drawn(top, 1, "y", n$plasmids); drawn(bot, 3, "y", t$share)
  save_fig(top / bot + plot_layout(heights = c(1, 3.1)), "fig_carriage_by_size", 7, 4.15, t)
}

# ================================================================== 2. orders, raw rates
fig_order_map <- function() {
  t <- big |> group_by(order) |> summarise(plasmids = n(), mb = sum(size_bp) / 1e6, rcgc = sum(n_rcgc), bgc = sum(n_bgc)) |>
    mutate(rcgc_per_mb = rcgc / mb, bgc_per_mb = bgc / mb,
           pole = case_when(order == "Pseudomonadales" ~ "catabolic pole",
                            order %in% c("Bacillales", "Streptomycetales") ~ "biosynthetic pole", TRUE ~ "other orders"))
  lab <- t |> group_by(bgc_per_mb, rcgc_per_mb, pole) |> summarise(order = paste(order, collapse = ", "), .groups = "drop")   # two orders sit at 0, 0
  p <- ggplot(t, aes(bgc_per_mb, rcgc_per_mb)) +
    geom_abline(slope = 1, intercept = 0, colour = GREY, linewidth = 0.45, linetype = "42") +
    geom_point(aes(size = mb, colour = pole), alpha = 0.9) +
    geom_text_repel(data = lab, nudge_y = ifelse(lab$order %in% c("Rhizobiales", "Enterobacterales"), 0.3, 0), aes(label = order, fontface = ifelse(pole == "other orders", "plain", "bold")), family = font, size = pt(9.5),
                    colour = INK, segment.colour = RULE, segment.size = 0.3, box.padding = 0.4, point.padding = 0.3, min.segment.length = 0.2, max.overlaps = Inf, seed = 11) +
    annotate("text", x = 3.42, y = 3.3, label = "equal rates", hjust = 0, size = pt(9.5), colour = GREY, family = font) +
    scale_size_area(max_size = 10, breaks = c(10, 50, 200), labels = \(x) paste(x, "Mb")) +
    scale_colour_manual(values = c("catabolic pole" = COL[["rCGC"]], "biosynthetic pole" = COL[["BGC"]], "other orders" = NEUTRAL),
                        breaks = c("catabolic pole", "biosynthetic pole", "other orders")) +
    guides(colour = guide_legend(order = 1, override.aes = list(size = 3.2)), size = guide_legend(order = 2, override.aes = list(colour = NEUTRAL))) +
    coord_cartesian(xlim = c(-0.15, 5.4), ylim = c(-0.15, 3.35)) +
    labs(x = "Biosynthetic clusters (BGCs) per Mb", y = "Catabolic clusters (rCGCs) per Mb")
  drawn(p, 2, "x", t$bgc_per_mb); drawn(p, 2, "y", t$rcgc_per_mb)
  save_fig(p, "fig_order_map", 7, 4.1, t)
}

# ================================================================== 3. the link under nine size models
SIZE_LAB <- c(deciles = "10 size groups (reported)", bins20 = "20 size groups", linear = "straight line", spline8 = "spline, 8 df",
              spline6 = "spline, 6 df", cubic = "cubic", spline4 = "spline, 4 df", quadratic = "quadratic", `deciles+linear` = "10 groups + line")
fig_ladder <- function() {
  t <- sc |> filter(section == "1 Q1", variant != "shared DNA removed from outcome") |>
    mutate(panel = case_when(term == "rCGC count ~ carries a BGC" & variant == "all clusters" ~ "a  rCGCs, given a BGC",
                             term == "rCGC count ~ carries a BGC" ~ "b  Shared DNA removed",
                             variant == "all clusters" ~ "c  BGCs, given an rCGC"), sig = p_max < 0.05) |> filter(!is.na(panel))
  ord <- t |> filter(panel == "a  rCGCs, given a BGC") |> arrange(dqaic)
  t <- t |> mutate(label = factor(SIZE_LAB[size_model], levels = SIZE_LAB[ord$size_model]),
                   who = ifelse(size_model == "deciles", "reported", "other"))
  stopifnot(nrow(t) == 27)
  p <- ggplot(t, aes(rr, label)) + one() +
    geom_linerange(aes(xmin = lo, xmax = hi, colour = who), linewidth = 0.7) +
    geom_point(aes(colour = who, fill = ifelse(sig, who, "open")), shape = 21, size = 2.7, stroke = 0.9) +
    geom_text(aes(x = 3.25, label = sprintf("%.2f", rr)), hjust = 1, size = pt(9.5), family = font, colour = INK) +
    facet_wrap(~panel) + scale_x_log10(breaks = c(0.5, 0.7, 1, 1.5, 2), limits = c(0.5, 3.3)) +
    scale_colour_manual(values = c(reported = COL[["rCGC"]], other = INK), guide = "none") +
    scale_fill_manual(values = c(reported = COL[["rCGC"]], other = INK, open = "white"), guide = "none") +
    labs(x = "Rate ratio at equal size, within genus (log scale)", y = NULL,
         subtitle = "Size model, best fit at the bottom. Filled: p < 0.05 in all three clusterings. Bars: widest 95% CI.") + no_y
  drawn(p, 3, "x", t$rr, log = TRUE)
  save_fig(p, "fig_size_ladder", 7.3, 3.95, t |> select(panel, term, variant, size_model, n, rr, lo, hi, p_max, dqaic))
}

# ================================================================== 4. mobility: where clusters sit, and the transfer region
fig_mobility <- function() {
  cls <- c("conjugative", "mobilizable", "non-mobilizable")
  a <- cnt |> mutate(one = 1) |> pivot_longer(c(one, mb, n_rcgc, n_bgc), names_to = "k", values_to = "v") |>
    group_by(k, predicted_mobility) |> summarise(total = sum(v)) |> mutate(share = 100 * total / sum(total)) |> ungroup() |>
    mutate(what = factor(recode(k, one = "Plasmids", mb = "DNA", n_rcgc = "rCGCs", n_bgc = "BGCs"), rev(c("Plasmids", "DNA", "BGCs", "rCGCs"))),
           cls = factor(predicted_mobility, rev(cls)))
  stopifnot(nrow(a) == 12)
  fills <- c(conjugative = "#4D4D4D", mobilizable = "#9A9A9A", `non-mobilizable` = "#DADADA")
  pa <- ggplot(a, aes(share, what, fill = cls)) + geom_col(width = 0.62, colour = "white", linewidth = 0.7) +
    geom_text(aes(label = sprintf("%.0f%%", share), colour = cls == "conjugative"), position = position_stack(vjust = 0.5), size = pt(10),
              family = font, show.legend = FALSE) +
    scale_fill_manual(values = fills, breaks = cls) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = INK), guide = "none") +
    scale_x_continuous(expand = expansion(0)) + labs(x = NULL, y = NULL, title = "a  Share on each mobility class") + bare
  b <- sc |> filter(section == "5 Q5 transfer region") |> mutate(kb = parse_number(variant))
  pb <- ggplot(b, aes(rr, factor(kb, rev(sort(kb))))) + one() + geom_linerange(aes(xmin = lo, xmax = hi), colour = COL[["rCGC"]], linewidth = 0.7) +
    geom_point(shape = 21, size = 2.8, stroke = 0.9, colour = COL[["rCGC"]], fill = "white") +
    geom_text(aes(x = 1.24, label = sprintf("%.2f", rr)), hjust = 0, size = pt(9.5), family = font, colour = INK) +
    scale_x_log10(breaks = c(0.6, 0.8, 1, 1.2), limits = c(0.55, 1.36)) +
    labs(x = "rCGC rate, conjugative vs non-mobilizable (log scale)", y = "Transfer DNA\ndiscounted, kb",
         title = "b  The conjugative deficit, less the transfer region") + no_y
  drawn(pa, 1, "x", a |> arrange(what) |> group_by(what) |> arrange(desc(cls), .by_group = TRUE) |> mutate(x = cumsum(share)) |> pull(x))
  drawn(pb, 3, "x", b$rr, log = TRUE)
  save_fig(pa / pb + plot_layout(heights = c(1, 1.05)), "fig_mobility_share", 6.8, 4.1, a |> transmute(panel = "a", row = as.character(what), class = predicted_mobility, total, share))
  write_csv(b |> transmute(kb_discounted = kb, n, rr, lo, hi, p_max, share_explained), file.path(OUT, "fig_mobility_share_transfer.csv"))
}

# ================================================================== 5. EPS: where it sits, and its link to rCGCs
fig_eps <- function() {
  a <- cnt |> mutate(mega = size_bp > 1e6) |> summarise(Plasmids = mean(mega), DNA = sum(mb[mega]) / sum(mb), rCGCs = sum(n_rcgc[mega]) / sum(n_rcgc),
      BGCs = sum(n_bgc[mega]) / sum(n_bgc), `EPS, all calls` = sum(n_eps_loose[mega]) / sum(n_eps_loose),
      `EPS, named types` = sum(n_eps_strict[mega]) / sum(n_eps_strict)) |> pivot_longer(everything(), names_to = "what", values_to = "share") |>
    mutate(share = 100 * share, what = factor(what, rev(c("Plasmids", "DNA", "BGCs", "rCGCs", "EPS, all calls", "EPS, named types"))),
           f = case_when(grepl("EPS", what) ~ "EPS", what == "rCGCs" ~ "rCGC", what == "BGCs" ~ "BGC", TRUE ~ "none"))
  pa <- ggplot(a, aes(share, what, fill = f)) + geom_col(width = 0.6, show.legend = FALSE) +
    geom_text(aes(label = ifelse(share < 10, sprintf("%.1f%%", share), sprintf("%.0f%%", share))), hjust = -0.15, size = pt(10), family = font, colour = INK) +
    scale_fill_manual(values = c(COL, none = NEUTRAL)) + scale_x_continuous(expand = expansion(c(0, 0.2))) +
    labs(x = NULL, y = NULL, title = "a  Share on the 115 plasmids > 1 Mb") + bare
  stopifnot(sum(cnt$size_bp > 1e6) == 115)
  b <- sc |> filter(section == "2 Q7", size_model %in% c("deciles", "bins20", "linear", "quadratic", "spline6")) |>
    mutate(label = factor(sub(" \\(reported\\)", "", SIZE_LAB[size_model]), rev(sub(" \\(reported\\)", "", SIZE_LAB[c("deciles", "bins20", "linear", "quadratic", "spline6")]))),
           tier = factor(variant, c("all EPS calls", "strict EPS calls"), c("all calls", "named types")), sig = p_max < 0.05)
  stopifnot(nrow(b) == 10)
  pd <- position_dodge(0.55, reverse = TRUE)
  pb <- ggplot(b, aes(rr, label, group = tier)) + one() + geom_linerange(aes(xmin = lo, xmax = hi), position = pd, colour = COL[["EPS"]], linewidth = 0.7) +
    geom_point(aes(shape = tier, fill = sig), position = pd, colour = COL[["EPS"]], size = 2.6, stroke = 0.9) +
    scale_shape_manual(values = c(21, 24)) + scale_fill_manual(values = c(`TRUE` = COL[["EPS"]], `FALSE` = "white"), guide = "none") +
    guides(shape = guide_legend(override.aes = list(fill = "white"))) + scale_x_log10(breaks = c(0.7, 1, 1.5, 2)) +
    labs(x = "rCGC rate ratio (log scale)", y = NULL, title = "b  rCGCs on plasmids with EPS,\n    by size model") + no_y
  drawn(pa, 1, "x", a$share); drawn(pb, 3, "x", b$rr, log = TRUE)
  save_fig(pa + pb + plot_layout(widths = c(1, 1.1)), "fig_eps_size", 7.1, 3.95, a |> transmute(what = as.character(what), share_on_plasmids_over_1Mb = share))
  write_csv(b |> select(tier, size_model, n, rr, lo, hi, p_max), file.path(OUT, "fig_eps_size_models.csv"))
}

fig_carriage(); fig_order_map(); fig_ladder(); fig_mobility(); fig_eps()
