"""The matplotlib figures, drawn after the conventions of the closest papers.

  fig_substrate_matrix  share of each order's rule hits by substrate class: the dot matrix of
                        Li et al. 2025 Nat Commun 16:8400 (rhizoSMASH), Fig 2a,
                        doi 10.1038/s41467-025-63526-8
  fig_family_spread     share of rCGCs and BGCs whose family spans two or more units, by rank:
                        Redondo-Salvo et al. 2020 Nat Commun 11:3602, Fig 2a,
                        doi 10.1038/s41467-020-17278-2; Holm and FDR over the 15 tests on the mark
The other five deck figures are drawn by make_figures.R.

Every number is read from derived/ (run 2); nothing is typed in. Each figure is written as
figures/<name>.png (300 dpi), .svg and the .csv it plots.

Usage: python3 scripts/make_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "derived")
R2 = os.path.join(D, "run2")
OUT = os.path.join(ROOT, "figures")

# ------------------------------------------------------------------ style (deck template)
for f in ["calibri.ttf", "calibrib.ttf", "calibrii.ttf", "calibriz.ttf"]:
    p = os.path.join("/mnt/c/Windows/Fonts", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
INK, GREY, RULE, GRID = "#222222", "#666666", "#BFBFBF", "#E3E3E3"
RCGC, BGC, NEUTRAL = "#B02A40", "#3B78B8", "#A6A6A6"     # validated pair, all-pairs ΔE 26.3
plt.rcParams.update({
    "font.family": "Calibri", "font.size": 11, "text.color": INK,
    "axes.edgecolor": RULE, "axes.labelcolor": INK, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": GREY, "ytick.color": GREY, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.frameon": False, "legend.fontsize": 10,
    "svg.fonttype": "none", "savefig.dpi": 300, "figure.dpi": 100,
})


def save(fig, name, table):
    fig.savefig(os.path.join(OUT, name + ".png"))
    fig.savefig(os.path.join(OUT, name + ".svg"))
    table.to_csv(os.path.join(OUT, name + ".csv"), index=False, float_format="%.6g")
    plt.close(fig)
    print("wrote figures/%s.{png,svg,csv}" % name)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for k, i in enumerate(o):
        run = max(run, (len(p) - k) * p[i])
        adj[i] = min(1.0, run)
    return adj



# ------------------------------------------------------------------ data
cnt = pd.read_csv(os.path.join(R2, "rcgc_counts_full.csv"))
cnt = cnt[cnt.n_rcgc.notna()].copy()
cnt["mb"] = cnt.size_bp / 1e6


# ================================================================== 1. substrate dot matrix
def fig_substrates():
    sub = pd.read_csv(os.path.join(R2, "substrate_profiles_by_order.csv"))
    cls = cnt.groupby("order")["class"].agg(lambda s: s.mode()[0])
    cats = sub.groupby("category").hits.sum().sort_values(ascending=False).index.tolist()
    hits = sub.groupby("order").order_hits.first()
    tab = sub.pivot(index="order", columns="category", values="share").reindex(columns=cats).fillna(0)
    assert abs(tab.loc["Pseudomonadales", "Aromatic"] - 0.636) < 0.001
    assert abs(tab.loc["Lactobacillales", "Carbohydrate"] - 0.812) < 0.001
    k = pd.DataFrame({"cls": cls.reindex(tab.index), "hits": hits})
    cls_n = k.groupby("cls").hits.sum()
    k["cls_n"] = k.cls.map(cls_n)
    k = k.sort_values(["cls_n", "cls", "hits"], ascending=[True, True, True])
    rows = k.index.tolist()                       # bottom to top
    y = np.arange(len(rows))

    fig = plt.figure(figsize=(7.55, 4.05))
    ax = fig.add_axes([0.37, 0.16, 0.45, 0.72])
    axb = fig.add_axes([0.84, 0.16, 0.14, 0.72], sharey=ax)
    smax = 520
    for yi, o in zip(y, rows):
        for xi, c in enumerate(cats):
            v = tab.loc[o, c]
            if v <= 0:
                ax.plot(xi, yi, "o", ms=2, color=RULE)
                continue
            ax.scatter(xi, yi, s=smax * v, color=RCGC, edgecolor="white", lw=0.8, zorder=3)
            if v >= 0.25:
                ax.text(xi, yi, "%d" % round(100 * v), fontsize=9, color="white", ha="center", va="center",
                        fontweight="bold", zorder=4)
    ax.set_xticks(range(len(cats)))
    wrap = {"Organic-acid": "Organic\nacid", "Amino-acid": "Amino\nacid", "Carbohydrate": "Carbo-\nhydrate",
            "Phytohormone": "Phyto-\nhormone", "Aromatic": "\nAromatic", "Amine": "\nAmine"}
    ax.set_xticklabels([wrap.get(c, c) for c in cats], fontsize=10, linespacing=0.95)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_yticks(y)
    ax.set_yticklabels(rows)
    ax.tick_params(axis="y", length=0)
    for sp in ["left", "bottom", "top"]:
        ax.spines[sp].set_visible(False)
    ax.set_xlim(-0.6, len(cats) - 0.4)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    for yi in y:
        ax.axhline(yi, color=GRID, lw=0.5, zorder=0)
    # class brackets, left of the order names
    pos = {}
    for i, o in enumerate(rows):
        pos.setdefault(k.loc[o, "cls"], []).append(i)
    for c, ii in pos.items():
        x0 = -0.43
        ax.plot([x0, x0], [min(ii) - 0.35, max(ii) + 0.35], color=GREY, lw=1, transform=ax.get_yaxis_transform(),
                clip_on=False)
        short = {"Alphaproteobacteria": "α-Proteobacteria", "Betaproteobacteria": "β-Proteobacteria",
                 "Gammaproteobacteria": "γ-Proteobacteria"}.get(c, c)
        ax.text(x0 - 0.012, (min(ii) + max(ii)) / 2, short, transform=ax.get_yaxis_transform(), ha="right",
                va="center", fontsize=9, color=GREY, clip_on=False)
    axb.barh(y, [hits[o] for o in rows], color=NEUTRAL, height=0.55)
    for yi, o in zip(y, rows):
        axb.text(hits[o] + 8, yi, str(hits[o]), va="center", fontsize=9.5, color=INK)
    axb.set_xlim(0, hits.max() * 1.35)
    axb.tick_params(axis="y", left=False, labelleft=False)
    axb.set_xticks([])
    for sp in ["left", "bottom"]:
        axb.spines[sp].set_visible(False)
    axb.set_title("Rule hits", fontsize=10, color=INK, loc="left", pad=4)
    for v, lab in [(0.1, "10%"), (0.25, "25%"), (0.5, "50%")]:
        ax.scatter([], [], s=smax * v, color=RCGC, edgecolor="white", label=lab)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, -0.01), ncol=3, title=None, handletextpad=0.2,
              columnspacing=1.0, fontsize=9.5, borderaxespad=0)
    fig.text(0.98, 0.04, "Dot area: share of the order’s rule hits; numbers ≥ 25%", ha="right", fontsize=9.5,
             color=GREY)
    t = tab.reindex(rows[::-1]).reset_index()
    t.insert(1, "class", [k.loc[o, "cls"] for o in t.order])
    t.insert(2, "rule_hits", [hits[o] for o in t.order])
    save(fig, "fig_substrate_matrix", t)


# ================================================================== 2. family spread, all cutoffs
def fig_spread():
    s = pd.read_csv(os.path.join(R2, "bigscape_stats.csv"))
    s2 = s[s.section == "S2"].copy()
    s2[["unit", "cut"]] = s2["item"].str.split(" c", expand=True)
    b = s[(s.section == "S2b") & s["item"].str.endswith(" base")].copy()
    b["holm"] = holm(b.p_max)
    b["bh"] = np.nan
    o = np.argsort(b.p_max.values)
    mm = len(b)
    bh = np.minimum.accumulate((b.p_max.values[o] * mm / np.arange(1, mm + 1))[::-1])[::-1]
    b.loc[b.index[o], "bh"] = np.minimum(bh, 1)
    b["unit"] = b["item"].str.split(" c").str[0]
    b["cut"] = b["item"].str.split(" c").str[1].str.replace(" base", "")
    ok = {r["item"] for _, r in b.iterrows() if r.holm < 0.05}
    assert ok == {"x_species c0.50 base", "x_taxfam c0.50 base", "x_order c0.50 base", "x_genus c0.50 base",
                  "x_mob c0.50 base", "x_taxfam c0.30 base"}, ok
    t = s2.drop(columns=["p_max"]).merge(b[["unit", "cut", "p_max", "holm", "bh"]], on=["unit", "cut"])
    units = [("x_species", "species"), ("x_genus", "genera"), ("x_taxfam", "bacterial\nfamilies"),
             ("x_order", "orders"), ("x_mob", "MOB clusters")]
    cuts = ["0.30", "0.50", "0.70"]
    fig, axes = plt.subplots(1, 3, figsize=(6.95, 3.95), sharey=True)
    fig.subplots_adjust(left=0.165, right=0.985, top=0.85, bottom=0.14, wspace=0.12)
    y = np.arange(len(units))[::-1]
    for ax, c in zip(axes, cuts):
        for yi, (u, lab) in zip(y, units):
            r = t[(t.unit == u) & (t.cut == c)].iloc[0]
            for k_, col, dy in [("BGC", BGC, -0.13), ("rCGC", RCGC, 0.13)]:
                ax.hlines(yi + dy, 100 * r[k_ + "_lo"], 100 * r[k_ + "_hi"], color=col, lw=1.1, alpha=0.9, zorder=2)
                ax.plot(100 * r[k_], yi + dy, "o", ms=7, color=col, mec="white", mew=1.2, zorder=3)
            mark = "Holm" if r.holm < 0.05 else ("FDR" if r.bh < 0.05 else "")
            if mark:
                ax.text(98, yi + 0.36, mark, fontsize=8.5, ha="right", va="center",
                        color=INK if mark == "Holm" else GREY, fontweight="bold" if mark == "Holm" else "normal")
        ax.set_xlim(0, 100)
        ax.set_xticks([0, 25, 50, 75, 100])
        ax.set_xticklabels(["0", "25", "50", "75", "100"], fontsize=9.5)
        ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)
        ax.set_title("cutoff %s" % c, fontsize=11, loc="left", pad=4, color=INK)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([lab for _, lab in units], fontsize=10.5)
    axes[0].set_ylim(-0.6, len(units) - 0.4)
    axes[1].set_xlabel("% of clusters whose family spans two or more", fontsize=10.5)
    h = [Line2D([], [], marker="o", ls="", ms=7, color=RCGC, mec="white", label="rCGCs"),
         Line2D([], [], marker="o", ls="", ms=7, color=BGC, mec="white", label="BGCs"),
         Line2D([], [], color=GREY, lw=1.1, label="95% CI, family bootstrap")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 1.0), ncol=3, handletextpad=0.3,
               columnspacing=1.2, fontsize=9.5)
    fig.text(0.985, 0.955, "Holm / FDR: adjusted p < 0.05 over 15 tests", ha="right", fontsize=9, color=GREY)
    out = t[["unit", "cut", "rCGC", "rCGC_lo", "rCGC_hi", "BGC", "BGC_lo", "BGC_hi", "fam_rcgc", "fam_bgc",
             "p_max", "holm", "bh"]]
    save(fig, "fig_family_spread", out)


if __name__ == "__main__":
    fig_substrates()
    fig_spread()
