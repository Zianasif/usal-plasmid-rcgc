"""Figures for the plasmid rCGC project, redrawn after the conventions of the closest papers.

Read on PubMed Central, 2026-12-11:
  Li et al. 2025 Nat Commun 16:8400 (rhizoSMASH), doi 10.1038/s41467-025-63526-8
      Fig 2a dot matrix of rCGC prevalence per taxon, taxa in lineage order;
      Fig 3b-c rCGCs per Mb with error bars.
  Saati-Santamaria 2023 Microbiol Spectr 11:e0152323, doi 10.1128/spectrum.01523-23
      Fig 3a BGC similarity network, clusters labelled with their host taxa.
  Redondo-Salvo et al. 2020 Nat Commun 11:3602, doi 10.1038/s41467-020-17278-2
      Figs 1, 3 networks coloured by host taxonomy; Fig 2a share of cross-taxon links by rank.
Where those papers show no inference, these figures add it: model rate ratios as forest plots
with lineage-clustered CIs, and the Holm verdict (rule since the 2026-12-11 audit) on the mark.

Every number is read from derived/ and checked against the audit; nothing is typed in.
Each figure is written as figures/<name>.png (300 dpi), .svg and the .csv it plots.

Usage: python3 scripts/make_figures.py
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "derived")
R2 = os.path.join(D, "run2")
OUT = os.path.join(ROOT, "figures")
RNG = np.random.default_rng(20261211)
NBOOT = 1999

# ------------------------------------------------------------------ style (deck template)
for f in ["calibri.ttf", "calibrib.ttf", "calibrii.ttf", "calibriz.ttf"]:
    p = os.path.join("/mnt/c/Windows/Fonts", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)
INK, GREY, RULE, GRID = "#222222", "#666666", "#BFBFBF", "#E3E3E3"
RCGC, BGC, NEUTRAL = "#B02A40", "#3B78B8", "#A6A6A6"     # validated pair, all-pairs ΔE 26.3
RCGC_LIGHT = "#E4A9B3"
HOST = ["#6A4CE2", "#D9A21B", "#00A383"]                  # validated, labels carry identity
CONTRA = "#2F4B7C"
plt.rcParams.update({
    "font.family": "Calibri", "font.size": 11, "text.color": INK,
    "axes.edgecolor": RULE, "axes.labelcolor": INK, "axes.linewidth": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "xtick.color": GREY, "ytick.color": GREY, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "legend.frameon": False, "legend.fontsize": 10,
    "svg.fonttype": "none", "savefig.dpi": 300, "figure.dpi": 100,
})


def save(fig, name, table, tight=False):
    kw = {"bbox_inches": "tight", "pad_inches": 0.06} if tight else {}
    fig.savefig(os.path.join(OUT, name + ".png"), **kw)
    fig.savefig(os.path.join(OUT, name + ".svg"), **kw)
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


def envelope(df):
    """Widest 95% CI over the three clustering schemes, and p_max (the audit's rule)."""
    lo = df[["lo_ptu", "lo_species", "lo_mob"]].min(axis=1)
    hi = df[["hi_ptu", "hi_species", "hi_mob"]].max(axis=1)
    pm = df[["p_ptu", "p_species", "p_mob"]].max(axis=1)
    return lo, hi, pm


def panel_letter(ax, s, x=-0.02):
    ax.text(x, 1.02, s, transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom", ha="right")


def logx(ax, ticks):
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels([("%g" % t) for t in ticks])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.axvline(1, color=GREY, lw=0.9, ls=(0, (3, 2)), zorder=1)
    ax.grid(axis="x", color=GRID, lw=0.6, zorder=0)


# ------------------------------------------------------------------ data
cnt = pd.read_csv(os.path.join(R2, "rcgc_counts_full.csv"))
cnt = cnt[cnt.n_rcgc.notna()].copy()
cnt["mb"] = cnt.size_bp / 1e6


# ================================================================== 1. size bands
def fig_size():
    bands = [(0, 10e3, "<10 kb"), (10e3, 50e3, "10–50 kb"), (50e3, 200e3, "50–200 kb"),
             (200e3, 1e6, "200 kb–1 Mb"), (1e6, 1e12, ">1 Mb")]
    rows = []
    for lo, hi, lab in bands:
        b = cnt[(cnt.size_bp >= lo) & (cnt.size_bp < hi)]
        g = b.groupby("species").agg(r=("n_rcgc", "sum"), c=("n_bgc", "sum"), m=("mb", "sum"))
        idx = RNG.integers(0, len(g), size=(NBOOT, len(g)))
        boot = {k: g[col].values[idx].sum(1) / g.m.values[idx].sum(1) for k, col in [("rcgc", "r"), ("bgc", "c")]}
        row = {"band": lab, "plasmids": len(b), "species": len(g), "mb": b.mb.sum(),
               "rcgc": int(b.n_rcgc.sum()), "bgc": int(b.n_bgc.sum())}
        for k in ["rcgc", "bgc"]:
            row[k + "_per_mb"] = row[k] / row["mb"]
            row[k + "_lo"], row[k + "_hi"] = np.percentile(boot[k], [2.5, 97.5])
        rows.append(row)
    t = pd.DataFrame(rows)
    assert t.plasmids.sum() == len(cnt) and t.loc[0, "rcgc"] == 0 and t.loc[0, "plasmids"] == 2565
    assert abs(t.loc[4, "rcgc_per_mb"] - 3.23) < 0.01 and abs(t.loc[0, "bgc_per_mb"] - 2.71) < 0.01

    fig, ax = plt.subplots(figsize=(6.7, 3.9))
    fig.subplots_adjust(left=0.1, right=0.98, top=0.88, bottom=0.15)
    x = np.arange(len(t))
    for k, col, off, lab in [("rcgc", RCGC, -0.13, "rCGCs"), ("bgc", BGC, 0.13, "BGCs")]:
        ax.vlines(x + off, t[k + "_lo"], t[k + "_hi"], color=col, lw=1.6, zorder=2)
        ax.plot(x + off, t[k + "_per_mb"], "o", ms=8, color=col, mec="white", mew=1.5, zorder=3, label=lab)
        for xi, v in zip(x + off, t[k + "_per_mb"]):
            ax.text(xi + (-0.09 if k == "rcgc" else 0.09), max(v, 0.12), "0" if v == 0 else "%.2f" % v,
                    fontsize=9.5, color=GREY, ha="right" if k == "rcgc" else "left", va="center")
    ax.set_xticks(x)
    ax.set_xticklabels(["%s\nn = %s" % (b, format(n, ",")) for b, n in zip(t.band, t.plasmids)], fontsize=10.5)
    ax.set_xlim(-0.6, len(t) - 0.4)
    ax.set_ylim(0, max(t.rcgc_hi.max(), t.bgc_hi.max()) * 1.08)
    ax.set_ylabel("Clusters per Mb")
    ax.grid(axis="y", color=GRID, lw=0.6, zorder=0)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="upper left", ncol=2, bbox_to_anchor=(0, 1.13), handletextpad=0.3, columnspacing=1.2)
    ax.text(1, 1.1, "95% CI: bootstrap over host species", transform=ax.transAxes, ha="right", fontsize=9.5,
            color=GREY)
    save(fig, "fig_size_bands", t)
    return t


# ================================================================== 2. order forest
def fig_orders():
    m = pd.read_csv(os.path.join(R2, "order_models_clustered.csv"))
    out = {}
    for key, model in [("A", "A_rcgc_rate"), ("B", "B_rcgc_bgc_balance")]:
        s = m[m.model == model].copy()
        s["lo"], s["hi"], s["p_max"] = envelope(s)
        s["holm"] = holm(s.p_max)
        out[key] = s.set_index("order")
    # filled = holds (Holm < 0.05) under linear, quadratic and spline size (audit_size_control.py)
    sc = pd.read_csv(os.path.join(D, "audit", "size_control.csv"))
    for key, sec in [("A", "4 Q2 rate"), ("B", "4 Q2 balance")]:
        hs = sc[sc.section == sec].pivot(index="term", columns="size_model", values="holm")
        assert hs.shape[1] == 3 and np.allclose(hs["linear"].reindex(out[key].index), out[key].holm, rtol=1e-3)
        out[key]["holm_worst"] = hs.max(axis=1)
    # the audit's verdicts (derived/audit/audit_statistics.txt, section 1)
    assert set(out["A"].index[out["A"].holm < 0.05]) == {"Bacillales", "Enterobacterales"}
    assert set(out["A"].index[out["A"].holm_worst < 0.05]) == {"Bacillales"}
    assert set(out["B"].index[out["B"].holm < 0.05]) == {"Streptomycetales", "Bacillales", "Pseudomonadales"}
    assert set(out["B"].index[out["B"].holm_worst < 0.05]) == {"Streptomycetales", "Bacillales", "Pseudomonadales"}
    ref = "Rhizobiales"
    big = cnt[cnt.size_bp >= 50e3].groupby("order").filter(lambda g: len(g) >= 40)
    n = big.groupby("order").size()
    rows_b = out["B"].rr.sort_values().index.tolist()
    rows = [o for o in out["A"].index if o not in rows_b and o != ref]
    lo_part = [o for o in rows_b if out["B"].rr[o] < 1]
    hi_part = [o for o in rows_b if out["B"].rr[o] >= 1]
    rows = rows + lo_part + [ref] + hi_part        # bottom to top: balance rising, reference in place
    y = np.arange(len(rows))

    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.05), sharey=True)
    fig.subplots_adjust(left=0.235, right=0.985, top=0.86, bottom=0.2, wspace=0.08)
    specs = [(axes[0], "A", "rCGC rate", [0.03, 0.1, 0.3, 1, 3], (0.01, 5)),
             (axes[1], "B", "rCGC : BGC balance", [0.1, 0.3, 1, 3, 10, 30], (0.06, 45))]
    table = []
    for ax, key, title, ticks, xl in specs:
        logx(ax, ticks)
        ax.set_xlim(*xl)
        s = out[key]
        for yi, o in zip(y, rows):
            if o == ref:
                ax.plot(1, yi, "D", ms=6.5, color=GREY, mec="white", mew=1.2, zorder=3)
                continue
            if o not in s.index:
                ax.text(1, yi, "0 BGCs: not fitted", fontsize=9.5, color=GREY, ha="center", va="center",
                        bbox=dict(fc="white", ec="none", pad=1))
                continue
            r = s.loc[o]
            sig = r.holm_worst < 0.05
            ax.hlines(yi, r.lo, r.hi, color=RCGC, lw=1.6, zorder=2)
            ax.plot(r.rr, yi, "o", ms=7.5, color=RCGC if sig else "white", mec=RCGC, mew=1.6, zorder=3)
            table.append({"panel": title, "order": o, "n": int(n[o]), "rr": r.rr, "ci_lo_widest": r.lo,
                          "ci_hi_widest": r.hi, "p_max": r.p_max, "holm": r.holm,
                          "holm_worst_of_3_size_models": r.holm_worst})
        ax.set_title(title, fontsize=12, fontweight="bold", loc="left", pad=6)
        ax.set_xlabel("Rate ratio vs Rhizobiales, log scale", fontsize=10.5)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        panel_letter(ax, "ab"[key == "B"], x=-0.01)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(["%s  (%d)" % (o, n[o]) for o in rows])
    lab = axes[0].get_yticklabels()[rows.index(ref)]
    lab.set_color(GREY)
    axes[0].set_ylim(-0.7, len(rows) - 0.3)
    h = [Line2D([], [], marker="o", ls="", ms=7.5, color=RCGC, mec=RCGC, label="Holm p < 0.05 in 3 size models"),
         Line2D([], [], marker="o", ls="", ms=7.5, color="white", mec=RCGC, mew=1.6, label="not in all 3"),
         Line2D([], [], marker="D", ls="", ms=6.5, color=GREY, mec="white", label="reference"),
         Line2D([], [], color=RCGC, lw=1.6, label="widest 95% CI")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 1.0), ncol=4, handletextpad=0.3,
               columnspacing=1.0, fontsize=9.5)
    save(fig, "fig_order_forest", pd.DataFrame(table))


# ================================================================== 3. substrate dot matrix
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


# ================================================================== 4. KofamScan states per rule
def fig_kofam(min_n=20):
    k = pd.read_csv(os.path.join(D, "rule_kofam_support.csv"))
    per = pd.read_csv(os.path.join(D, "rcgc_kofam_support.csv"))
    k["pct_supported"] = k.pct_anchor_core
    states = ["pct_supported", "pct_consistent", "pct_silent", "pct_contradicted"]
    cur = k[k.support != "uncurated"]
    assert np.allclose(cur[states].sum(axis=1), 100, atol=0.2)
    st = per.state.value_counts()
    allrow = {"rule": "All rule calls", "n_rcgc": int(st.sum()), "support": "all"}
    for s_ in ["supported", "consistent", "silent", "contradicted"]:
        allrow["pct_" + s_] = 100 * st.get(s_, 0) / st.sum()
    assert abs(allrow["pct_supported"] - 78.5) < 0.1 and abs(allrow["pct_contradicted"] - 12.5) < 0.1
    show = k[k.n_rcgc >= min_n].copy()
    show = show.sort_values(["pct_supported", "n_rcgc"], ascending=[False, True])   # bottom to top
    unc = show[show.support == "uncurated"]
    show = pd.concat([unc, show[show.support != "uncurated"]])
    rows = show.to_dict("records") + [allrow]
    y = np.arange(len(rows))
    colors = [RCGC, RCGC_LIGHT, "#D9D9D9", CONTRA]
    names = ["Supported: anchor enzyme present", "Consistent: pathway KO, no anchor", "Silent: no KO",
             "Contradicted: KOs, none expected"]

    fig, ax = plt.subplots(figsize=(7.3, 4.25))
    fig.subplots_adjust(left=0.33, right=0.965, top=0.87, bottom=0.07)
    for yi, r in zip(y, rows):
        if r["support"] == "uncurated":
            ax.barh(yi, 100, color="white", edgecolor=NEUTRAL, hatch="////", lw=0, height=0.72)
            ax.text(50, yi, "uncurated: no anchor KO defined", fontsize=8.5, color=INK, ha="center", va="center",
                    bbox=dict(fc="white", ec="none", pad=0.6))
            continue
        left = 0
        for s_, c in zip(states, colors):
            v = r[s_]
            if v > 0:
                ax.barh(yi, v, left=left, color=c, height=0.72, edgecolor="white", lw=0.8)
                if v >= 15 and s_ in ("pct_supported", "pct_contradicted"):
                    ax.text(left + v / 2, yi, "%d" % round(v), fontsize=8.5, color="white", ha="center",
                            va="center", fontweight="bold")
            left += v
    ax.set_yticks(y)
    ax.set_yticklabels(["%s  (%s)" % (r["rule"].replace("_", " "), format(r["n_rcgc"], ",")) for r in rows],
                       fontsize=9)
    ax.get_yticklabels()[-1].set_fontweight("bold")
    ax.axhline(len(rows) - 1.5, color=RULE, lw=0.8)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xticklabels(["0", "25", "50", "75", "100%"], fontsize=9)
    ax.tick_params(axis="both", length=0)
    for sp in ["left", "top"]:
        ax.spines[sp].set_visible(False)
    fig.legend(handles=[Patch(color=c, label=nm) for c, nm in zip(colors, names)], loc="upper left",
               bbox_to_anchor=(0.005, 1.0), ncol=2, fontsize=9, handlelength=1.0, handletextpad=0.4,
               columnspacing=1.0)
    t = pd.DataFrame(rows)[["rule", "n_rcgc", "support"] + states][::-1]
    save(fig, "fig_kofam_rules", t)
    return len(show), int(show.n_rcgc.sum()), int(k.n_rcgc.sum())


# ================================================================== 5. family spread, all cutoffs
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


# ================================================================== 6. network by host order
def fig_network():
    nodes = pd.read_csv(os.path.join(R2, "bigscape_rcgc_layout.nodes.csv"))
    edges = pd.read_csv(os.path.join(R2, "bigscape_rcgc_layout.edges.csv"))
    meta = pd.read_csv(os.path.join(R2, "bigscape_clusters.csv"), usecols=["bgc", "order", "genus", "label"])
    n = nodes.merge(meta, on="bgc", how="left")
    assert n.order.notna().all()
    top = n.order.value_counts().index[:3].tolist()
    assert top == ["Rhizobiales", "Burkholderiales", "Enterobacterales"], top
    cmap = dict(zip(top, HOST))
    n["col"] = n.order.map(cmap).fillna(NEUTRAL)
    n["host"] = n.order.where(n.order.isin(top), "other orders")
    fam = n.groupby("family").agg(size=("bgc", "size"), orders=("order", "nunique"), genera=("genus", "nunique"),
                                  rule=("label", lambda s: s.str.split(";").explode().mode()[0]),
                                  x0=("x", "min"), x1=("x", "max"), y1=("y", "max")).sort_values("size",
                                                                                                ascending=False)
    pos = n.set_index("bgc")[["x", "y"]]

    def draw(sel, figsize, fname, label_size):
        nn = n[n.family.isin(sel)]
        if figsize[1] is None:     # height from the layout's aspect, so the page has no empty band
            xr, yr = nn.x.max() - nn.x.min() + 1.2, nn.y.max() - nn.y.min() + 2.4
            figsize = (figsize[0], figsize[0] * 0.99 * yr / xr + 0.46)
        ee = edges[edges.a.isin(nn.bgc) & edges.b.isin(nn.bgc)]
        fig = plt.figure(figsize=figsize)
        ax = fig.add_axes([0.005, 0.005, 0.99, 0.99 - 0.45 / figsize[1]])
        xa, ya = pos.loc[ee.a].values, pos.loc[ee.b].values
        segs = np.stack([xa, ya], axis=1)
        from matplotlib.collections import LineCollection
        ax.add_collection(LineCollection(segs, colors="#CFCFCF", linewidths=0.35, zorder=1))
        for h_ in ["other orders"] + top[::-1]:
            g = nn[nn.host == h_]
            ax.scatter(g.x, g.y, s=22 if len(sel) < 20 else 12, color=g.col, edgecolor="white", lw=0.5, zorder=2)
        for f_, r in fam.loc[sel].iterrows():
            ax.text((r.x0 + r.x1) / 2, r.y1 + 0.3, "%s\n%d · %d %s" % (r.rule.replace("_", " "), r["size"],
                                                                        r.orders, "order" if r.orders == 1 else "orders"),
                    ha="center", va="bottom", fontsize=label_size, color=INK, linespacing=1.05,
                    fontweight="bold" if r.orders >= 3 else "normal")
        ax.set_aspect("equal")
        ax.set_anchor("N")
        ax.axis("off")
        ax.autoscale_view()
        x0, x1 = nn.x.min(), nn.x.max()
        y0, y1 = nn.y.min(), nn.y.max()
        ax.set_xlim(x0 - 0.6, x1 + 0.6)
        ax.set_ylim(y0 - 0.4, y1 + 2.0)
        cnts = nn.host.value_counts()
        h = [Line2D([], [], marker="o", ls="", ms=7, color=c, mec="white", label="%s (%d)" % (o, cnts.get(o, 0)))
             for o, c in zip(top + ["other orders"], HOST + [NEUTRAL])]
        fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 1.0), ncol=4, handletextpad=0.2,
                   columnspacing=1.2, fontsize=10)
        save(fig, fname, nn[["bgc", "family", "order", "genus", "label", "x", "y"]], tight=True)

    first_rows = fam[fam.y1 > -9].index.tolist() + fam[(fam.y1 <= -9) & (fam.y1 > -16)].index.tolist()
    draw(first_rows, (7.6, 3.75), "fig_network_host_order_top", 8)
    draw(fam.index.tolist(), (10.0, None), "fig_network_host_order_all", 6.5)
    return fam


# ================================================================== 7. mobility forest
def fig_mobility():
    m = pd.read_csv(os.path.join(R2, "mobility_models.csv"))
    m["lo"], m["hi"], m["p_max"] = envelope(m)
    main = m[m.model.isin(["A rCGC", "B BGC", "C balance"])].copy()
    main["holm"] = holm(main.p_max)
    assert (main.holm >= 0.05).all() and abs(main.loc[(main.model == "A rCGC") & (main.term == "conjugative"),
                                                        "holm"].iloc[0] - 0.25) < 0.01
    m = m.merge(main[["model", "term", "holm"]], on=["model", "term"], how="left")
    rows = [("A rCGC", "rCGCs", RCGC, "main"), ("B BGC", "BGCs", BGC, "main"),
            ("C balance", "rCGC : BGC balance", INK, "main"),
            ("A without > 1 Mb", "rCGCs, plasmids ≤ 1 Mb", RCGC, "sens"),
            ("A size bands", "rCGCs, size bands", RCGC, "sens"),
            ("A within Rhizobiales", "Rhizobiales", RCGC, "within"),
            ("A within Burkholderiales", "Burkholderiales", RCGC, "within"),
            ("A within Rhodobacterales", "Rhodobacterales", RCGC, "within"),
            ("A within Enterobacterales", "Enterobacterales", RCGC, "within")]
    ypos, yy = [], 0.0
    prev = None
    for r in rows:
        if prev is not None and r[3] != prev:
            yy += 0.6
        ypos.append(yy)
        yy += 1
        prev = r[3]
    ypos = -np.array(ypos)
    fig, axes = plt.subplots(1, 2, figsize=(6.7, 3.95), sharey=True)
    fig.subplots_adjust(left=0.29, right=0.985, top=0.86, bottom=0.15, wspace=0.08)
    table = []
    for ax, term, title in [(axes[0], "conjugative", "Conjugative"), (axes[1], "mobilizable", "Mobilizable")]:
        logx(ax, [0.2, 0.5, 1, 2, 5])
        ax.set_xlim(0.14, 6)
        for yi, (model, lab, col, grp) in zip(ypos, rows):
            r = m[(m.model == model) & (m.term == term)].iloc[0]
            ax.hlines(yi, r.lo, r.hi, color=col, lw=1.6, zorder=2)
            sig = (r.holm < 0.05) if grp == "main" else False
            ax.plot(r.rr, yi, "o", ms=7.5, color=col if sig else "white", mec=col, mew=1.6, zorder=3)
            if grp == "main" and r.p_max < 0.05:
                ax.text(r.hi * 1.08, yi, "p %.2f, Holm %.2f" % (r.p_max, r.holm), fontsize=8.5, color=GREY,
                        va="center")
            table.append({"term": term, "model": model, "n": int(r.n), "rr": r.rr, "ci_lo_widest": r.lo,
                          "ci_hi_widest": r.hi, "p_max": r.p_max, "holm_over_6_main": r.holm})
        ax.set_title(title + " vs non-mobilizable", fontsize=11.5, fontweight="bold", loc="left", pad=6)
        ax.set_xlabel("Rate ratio, log scale", fontsize=10.5)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([r[1] for r in rows], fontsize=10)
    groups = [("Main models", [i for i, r in enumerate(rows) if r[3] == "main"]),
              ("Sensitivity", [i for i, r in enumerate(rows) if r[3] == "sens"]),
              ("Within one order", [i for i, r in enumerate(rows) if r[3] == "within"])]
    for name, ii in groups:
        axes[0].text(-0.73, ypos[ii[0]] + 0.62, name, transform=axes[0].get_yaxis_transform(), fontsize=9.5,
                     color=GREY, fontweight="bold", va="center", ha="left", clip_on=False)
    axes[0].set_ylim(ypos.min() - 0.6, 1.0)
    h = [Line2D([], [], marker="o", ls="", ms=7.5, color="white", mec=GREY, mew=1.6, label="not significant after Holm (6 tests)"),
         Line2D([], [], color=GREY, lw=1.6, label="95% CI, widest of 3 clusterings")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 1.0), ncol=2, handletextpad=0.3,
               columnspacing=1.2, fontsize=9.5)
    save(fig, "fig_mobility_forest", pd.DataFrame(table))


# ================================================================== 8. EPS, with and without megaplasmids
def fig_eps():
    """epsSMASH (FINDINGS 12): the three raw associations, on plasmids >= 50 kb and again without
    plasmids > 1 Mb. Holm as derived/eps/eps_models.csv gives it, within each family of tests."""
    m = pd.read_csv(os.path.join(D, "eps", "eps_models.csv"))
    m["lo"], m["hi"], m["p_max"] = envelope(m)
    rows = [("rcgc", "all", "All EPS calls"), ("rcgc", "strict", "Strict calls"),
            ("mobilizable", "all", "All EPS calls"), ("mobilizable", "strict", "Strict calls"),
            ("conjugative", "all", "All EPS calls"), ("conjugative", "strict", "Strict calls")]
    groups = {"rcgc": "rCGCs on plasmids carrying EPS", "mobilizable": "EPS on mobilizable plasmids",
              "conjugative": "EPS on conjugative plasmids"}
    terms = {"with": {"rcgc": ("4 co-occurrence", "rCGC ~ any EPS"),
                      "mobilizable": ("6 mobility", "mobilizable (transfer region 0 kb discounted)"),
                      "conjugative": ("6 mobility", "conjugative (transfer region 0 kb discounted)")},
             "without": {"rcgc": ("7 sensitivity <=1 Mb", "rCGC ~ any EPS, 50 kb-1 Mb"),
                         "mobilizable": ("7 sensitivity <=1 Mb", "mobilizable, mobility, 50 kb-1 Mb, order FE"),
                         "conjugative": ("7 sensitivity <=1 Mb", "conjugative, mobility, 50 kb-1 Mb, order FE")}}

    def get(pop, key, tier):
        sec, term = terms[pop][key]
        r = m[(m.section == sec) & (m.term == term) & (m.tier == tier)]
        assert len(r) == 1, (pop, key, tier)
        return r.iloc[0]

    # the claims of FINDINGS 12, checked before drawing
    assert abs(get("with", "rcgc", "all").est - 1.66) < 0.01 and get("with", "rcgc", "all").holm < 0.05
    assert abs(get("without", "rcgc", "all").est - 1.20) < 0.01 and get("without", "rcgc", "all").holm >= 0.05
    assert abs(get("with", "mobilizable", "all").est - 1.55) < 0.01 and get("with", "mobilizable", "all").holm < 0.05
    assert abs(get("without", "mobilizable", "all").est - 0.73) < 0.01 and get("without", "mobilizable", "all").holm >= 0.05
    assert get("without", "conjugative", "all").holm < 0.05 and get("with", "conjugative", "strict").holm >= 0.05

    ypos, yy, prev = [], 0.0, None
    for key, _, _ in rows:
        if prev is not None and key != prev:
            yy += 0.75
        ypos.append(yy)
        yy += 1
        prev = key
    ypos = -np.array(ypos)
    fig, axes = plt.subplots(1, 2, figsize=(6.7, 3.95), sharey=True)
    fig.subplots_adjust(left=0.2, right=0.985, top=0.83, bottom=0.14, wspace=0.08)
    table = []
    for ax, pop, title in [(axes[0], "with", "Plasmids ≥ 50 kb"), (axes[1], "without", "Without plasmids > 1 Mb")]:
        logx(ax, [0.1, 0.2, 0.5, 1, 2, 5])
        ax.set_xlim(0.07, 9)
        for yi, (key, tier, _) in zip(ypos, rows):
            r = get(pop, key, tier)
            sig = r.holm < 0.05
            ax.hlines(yi, r.lo, r.hi, color=INK, lw=1.6, zorder=2)
            ax.plot(r.est, yi, "o", ms=7.5, color=INK if sig else "white", mec=INK, mew=1.6, zorder=3)
            ax.text(r.hi * 1.1, yi, "%.2f" % r.est, fontsize=9, color=INK if sig else GREY, va="center",
                    fontweight="bold" if sig else "normal")
            table.append({"population": title, "test": groups[key], "tier": tier, "section": r.section,
                          "rr": r.est, "ci_lo_widest": r.lo, "ci_hi_widest": r.hi, "p_max": r.p_max,
                          "holm_within_family": r.holm, "n": int(r.n)})
        ax.set_title(title, fontsize=11.5, fontweight="bold", loc="left", pad=6)
        ax.set_xlabel("Rate ratio, log scale", fontsize=10.5)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    axes[0].set_yticks(ypos)
    axes[0].set_yticklabels([r[2] for r in rows], fontsize=10)
    first = {}
    for i, (key, _, _) in enumerate(rows):
        first.setdefault(key, i)
    for key, i in first.items():
        axes[0].text(-0.36, ypos[i] + 0.68, groups[key], transform=axes[0].get_yaxis_transform(), fontsize=9.5,
                     color=GREY, fontweight="bold", va="center", ha="left", clip_on=False)
    axes[0].set_ylim(ypos.min() - 0.6, 1.0)
    h = [Line2D([], [], marker="o", ls="", ms=7.5, color=INK, mec=INK, mew=1.6, label="Holm < 0.05"),
         Line2D([], [], marker="o", ls="", ms=7.5, color="white", mec=INK, mew=1.6, label="n.s. after Holm"),
         Line2D([], [], color=INK, lw=1.6, label="95% CI, widest of 3 clusterings")]
    fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.005, 1.0), ncol=3, handletextpad=0.3,
               columnspacing=1.2, fontsize=9.5)
    save(fig, "fig_eps_megaplasmids", pd.DataFrame(table))


if __name__ == "__main__":
    fig_size()
    fig_orders()
    fig_substrates()
    print("kofam rows shown, rCGCs shown, all:", fig_kofam())
    fig_spread()
    fam = fig_network()
    print("network: families %d, >= 2 orders %d, >= 3 orders %d" % (len(fam), (fam.orders > 1).sum(),
                                                                     (fam.orders >= 3).sum()))
    fig_mobility()
    fig_eps()
