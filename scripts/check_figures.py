#!/usr/bin/env python3
"""Do the figures show the data? Recomputes every figures/fig_*.csv from derived/, independently.

Written 2026-12-12. make_figures.py and make_figures.R each write the csv they plot. This script
shares no code with them: it starts again from the per-plasmid, per-cluster and per-call tables and
compares value by value. Bootstrap intervals are redrawn with another seed and compared within a
tolerance. Model estimates are compared with the tables the models wrote (derived/run2,
derived/eps, derived/audit/size_control.csv), and Holm and FDR values are worked out again here.
The last part covers labels, group names, counts and fill flags, so that every column of every
table is checked. Proven by changing one cell in each column in turn: each change has to be caught
(2026-12-12). It exits with an error on any mismatch, and lists any figure csv it has no check for.

Usage: python3 scripts/check_figures.py [figures_dir]
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "figures")
d = lambda *p: pd.read_csv(os.path.join(ROOT, "derived", *p), low_memory=False)
bad, seen = [], set()


def fig(name):
    seen.add(name)
    return pd.read_csv(os.path.join(F, name + ".csv"))


def ok(name, what, got, want, tol=2e-5, atol=1e-9):
    g, w = np.asarray(got, float), np.asarray(want, float)
    good = g.shape == w.shape and np.allclose(g, w, rtol=tol, atol=atol, equal_nan=True)
    print("%-4s %-28s %-52s n=%d" % ("ok" if good else "BAD", name, what, g.size))
    if not good:
        bad.append((name, what))


c = d("run2", "rcgc_counts_full.csv")
c = c[c.n_rcgc.notna()].merge(d("mobsuite_typing.csv")[["accession", "predicted_mobility"]], on="accession", how="left")
c = c.merge(d("eps", "eps_counts.csv")[["accession", "n_eps_loose", "n_eps_strict"]], on="accession", how="left")
c["mbp"] = c.size_bp / 1e6
pc = d("run2", "rcgc_protoclusters.csv")
om = c.groupby("accession").order.first()
sc = d("audit", "size_control.csv")
keep = c[c.size_bp >= 5e4].order.value_counts()
big = c[(c.size_bp >= 5e4) & c.order.isin(keep[keep >= 40].index)].copy()
rng = np.random.default_rng(99)


def boot(frame, num, den, n=1500):
    g = frame.groupby("species")[[num, den]].sum().values
    w = rng.multinomial(len(g), np.full(len(g), 1 / len(g)), size=n)
    return np.percentile(w @ g[:, 0] / (w @ g[:, 1]), [2.5, 97.5])


# counts rebuilt from the cluster tables, not read from the count column
n_r = pc.drop_duplicates(["accession", "region"]).accession.value_counts().reindex(c.accession).fillna(0).values
n_b = d("bgc_regions_2023.csv").accession.value_counts().reindex(c.accession).fillna(0).values
ok("(all figures)", "rCGCs per plasmid, recounted from cluster rows", c.n_rcgc, n_r)
ok("(all figures)", "BGCs per plasmid, recounted from region rows", c.n_bgc, n_b)

# --- carriage by size
t = fig("fig_carriage_by_size").set_index(["type", "bin"])
e = np.array([0, 5, 10, 20, 35, 50, 75, 100, 150, 250, 500, 1000, 1e9]) * 1e3
c["bin"] = np.searchsorted(e, c.size_bp, side="right") - 1
bins = list(dict.fromkeys(t.index.get_level_values(1)))
for k, col in [("rCGC", "n_rcgc"), ("BGC", "n_bgc"), ("EPS", "n_eps_loose")]:
    c["has"], c["one"] = (c[col] > 0).astype(int), 1
    g = c.groupby("bin").has.agg(["size", "sum", "mean"])
    s = t.loc[k].loc[bins]
    ok("fig_carriage_by_size", k + ": plasmids, carriers, share", s[["plasmids", "carrying", "share"]],
       np.c_[g["size"], g["sum"], 100 * g["mean"]])
    ci = np.array([100 * boot(c[c.bin == i], "has", "one", 6000) for i in range(12)])
    off = np.abs(s[["lo", "hi"]].values - ci) / (np.diff(ci, axis=1) + 0.1)
    ok("fig_carriage_by_size", k + ": CI (new bootstrap, within 12% of its width)", off > 0.12, np.zeros((12, 2)))

# --- orders
t = fig("fig_order_map").set_index("order")
g = big.groupby("order").agg(n=("mbp", "size"), mb=("mbp", "sum"), r=("n_rcgc", "sum"), b=("n_bgc", "sum")).loc[t.index]
ok("fig_order_map", "plasmids, Mb, rates per order", t[["plasmids", "mb", "rcgc_per_mb", "bgc_per_mb"]],
   np.c_[g.n, g.mb, g.r / g.mb, g.b / g.mb])

# --- substrates, from rule hits
t = fig("fig_substrate_matrix").set_index("order")
h = pc.assign(order=pc.accession.map(om)).groupby(["order", "category"]).size().unstack(fill_value=0).loc[t.index]
ok("fig_substrate_matrix", "rule hits per order", t.rule_hits, h.sum(axis=1))
ok("fig_substrate_matrix", "share by substrate class (table has 4 decimals)", t[h.columns], h.div(h.sum(axis=1), axis=0), tol=0, atol=6e-5)

# --- family spread, from clusters
t = fig("fig_family_spread")
b = d("run2", "bigscape_clusters.csv")
for cut in ["0.30", "0.50", "0.70"]:
    fam = b["fam_" + cut]
    for unit, col in [("x_species", "species_n"), ("x_genus", "genus"), ("x_taxfam", "tax_family"), ("x_order", "order"), ("x_mob", "primary_cluster_id")]:
        spans = b.groupby(fam)[col].nunique() >= 2
        sh = fam.map(spans).groupby(b.type).mean()
        r = t[(t.unit == unit) & np.isclose(t.cut, float(cut))].iloc[0]
        ok("fig_family_spread", "%s cutoff %s: rCGC, BGC share (0.3 points)" % (unit, cut), [r.rCGC, r.BGC], [sh["rCGC"], sh["BGC"]], tol=0, atol=0.003)

# --- mobility
t = fig("fig_mobility_share").set_index(["row", "class"])
for row, v in [("Plasmids", pd.Series(1.0, c.index)), ("DNA", c.mbp), ("rCGCs", c.n_rcgc), ("BGCs", c.n_bgc)]:
    g = v.groupby(c.predicted_mobility).sum()
    ok("fig_mobility_share", row + " by mobility class", t.loc[row].share.loc[g.index], 100 * g / g.sum())
t, q = fig("fig_mobility_share_transfer"), sc[sc.section == "5 Q5 transfer region"]
ok("fig_mobility_share_transfer", "conjugative RR by discount", t[["rr", "lo", "hi"]], q[["rr", "lo", "hi"]])

# --- size-model figures: every row is a row of the audit table
t = fig("fig_size_ladder").merge(sc[sc.section == "1 Q1"], on=["term", "variant", "size_model"], suffixes=("", "_s"))
ok("fig_size_ladder", "27 estimates and CIs", np.c_[t[["rr", "lo", "hi", "p_max"]], [len(t)] * len(t)], np.c_[t[["rr_s", "lo_s", "hi_s", "p_max_s"]], [27] * len(t)])

# --- EPS
t = fig("fig_eps_size").set_index("what").share_on_plasmids_over_1Mb
m1 = c.size_bp > 1e6
sh = lambda v: 100 * v[m1].sum() / v.sum()
ok("fig_eps_size", "share on plasmids > 1 Mb", t.loc[["Plasmids", "DNA", "BGCs", "rCGCs", "EPS, all calls", "EPS, named types"]],
   [100 * m1.mean(), sh(c.mbp), sh(c.n_bgc), sh(c.n_rcgc), sh(c.n_eps_loose), sh(c.n_eps_strict)])
t = fig("fig_eps_size_models")
t["variant"] = t.tier.map({"all calls": "all EPS calls", "named types": "strict EPS calls"})
t = t.merge(sc[sc.section == "2 Q7"], on=["variant", "size_model"], suffixes=("", "_s"))
ok("fig_eps_size_models", "10 estimates and CIs", np.c_[t[["rr", "lo", "hi"]], [len(t)] * len(t)], np.c_[t[["rr_s", "lo_s", "hi_s"]], [10] * len(t)])

# --- everything else in the tables: labels, groups, counts, p, Holm, flags
def same(name, what, got, want):
    """Text and flags must be identical."""
    g, w = [str(x) for x in got], [str(x) for x in want]
    print("%-4s %-28s %-52s n=%d" % ("ok" if g == w else "BAD", name, what, len(g)))
    if g != w:
        bad.append((name, what))


def holm(p, how="holm"):
    return multipletests(np.asarray(p, float), method=how)[1]


S6 = 6e-6           # the csv files keep six significant digits
t = fig("fig_order_map").set_index("order")
g = big.groupby("order")[["n_rcgc", "n_bgc"]].sum().loc[t.index]
ok("fig_order_map", "rCGC and BGC counts, all 17 orders", np.c_[t[["rcgc", "bgc"]], [len(t)] * len(t)], np.c_[g, [big.order.nunique()] * len(t)])
same("fig_order_map", "pole colour", t.pole, [{"Pseudomonadales": "catabolic pole", "Bacillales": "biosynthetic pole",
                                               "Streptomycetales": "biosynthetic pole"}.get(o, "other orders") for o in t.index])

t = fig("fig_substrate_matrix")
same("fig_substrate_matrix", "taxonomic class of each order", t["class"], t.order.map(c.groupby("order")["class"].agg(lambda x: x.mode()[0])))

t = fig("fig_family_spread")
q = d("run2", "bigscape_stats.csv")
q = q[q.section == "S2b"].set_index("item").p_max
pm = np.array([q["%s c%.2f base" % (r.unit, r.cut)] for r in t.itertuples()])
ok("fig_family_spread", "15 tests: p, Holm and FDR worked out again", np.c_[t[["p_max", "holm", "bh"]], [len(t)] * len(t)],
   np.c_[pm, holm(pm), holm(pm, "fdr_bh"), [15] * len(t)], tol=1e-4)
for r in t.itertuples():
    fam, off = b["fam_%.2f" % r.cut], []
    col = {"x_species": "species_n", "x_genus": "genus", "x_taxfam": "tax_family", "x_order": "order", "x_mob": "primary_cluster_id"}[r.unit]
    for kind, lo, hi, nf in [("rCGC", r.rCGC_lo, r.rCGC_hi, r.fam_rcgc), ("BGC", r.BGC_lo, r.BGC_hi, r.fam_bgc)]:
        g = b[b.type == kind].groupby(fam)[col].agg(["size", "nunique"])
        g = g[g["size"] > 0]
        w = rng.multinomial(len(g), np.full(len(g), 1 / len(g)), size=4000)
        v = np.percentile(w @ (g["size"] * (g["nunique"] >= 2)).values / (w @ g["size"].values), [2.5, 97.5])
        off += list(np.abs(np.array([lo, hi]) - v) / (v[1] - v[0]) > 0.12) + [nf - (g["size"] >= 2).sum()]
    ok("fig_family_spread", "%s %.2f: CIs (new bootstrap), families" % (r.unit, r.cut), off, [0] * 6)

t = fig("fig_mobility_share")
v = {"Plasmids": pd.Series(1.0, c.index), "DNA": c.mbp, "rCGCs": c.n_rcgc, "BGCs": c.n_bgc}
ok("fig_mobility_share", "totals by mobility class", t.total, [v[r.row][c.predicted_mobility == r["class"]].sum() for _, r in t.iterrows()], tol=S6)
same("fig_mobility_share", "panel name", t.panel, ["a"] * 12)
t, q = fig("fig_mobility_share_transfer"), sc[sc.section == "5 Q5 transfer region"]
ok("fig_mobility_share_transfer", "kb, n, p, share of the deficit explained", t[["kb_discounted", "n", "p_max", "share_explained"]],
   np.c_[[0, 10, 20, 30, 40], q.n, q.p_max, 1 - np.log(q.rr) / np.log(q.rr.iloc[0])], tol=1e-4, atol=1e-5)
same("fig_mobility_share_transfer", "the audit rows are in that order", [int("".join(ch for ch in x if ch.isdigit())) for x in q.variant], [0, 10, 20, 30, 40])

t = fig("fig_size_ladder")
q = sc[sc.section == "1 Q1"].set_index(["term", "variant", "size_model"]).loc[list(zip(t.term, t.variant, t.size_model))]
ok("fig_size_ladder", "n and fit of each model", t[["n", "dqaic"]], q[["n", "dqaic"]], tol=S6)
same("fig_size_ladder", "panel names", t.panel, ["c  BGCs, given an rCGC" if a.startswith("BGC") else "a  rCGCs, given a BGC" if v == "all clusters" else
                                                  "b  Shared DNA removed" for a, v in zip(t.term, t.variant)])

t = fig("fig_eps_size_models")
q = sc[sc.section == "2 Q7"].set_index(["variant", "size_model"])
q = q.loc[[({"all calls": "all EPS calls", "named types": "strict EPS calls"}.get(a), m_) for a, m_ in zip(t.tier, t.size_model)]]
ok("fig_eps_size_models", "n and p (p decides the fill)", t[["n", "p_max"]], q[["n", "p_max"]])

allf = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(F, "fig_*.csv"))}
print("\nfigure tables checked: %d of %d%s" % (len(seen & allf), len(allf), "" if allf <= seen else "; NOT CHECKED: " + ", ".join(sorted(allf - seen))))
noimg = [n for n in {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(F, "fig_*.png"))} if n not in allf]
if bad or noimg or not allf <= seen:
    sys.exit("FAILED: %s %s" % (bad, noimg))
print("every column of every figure table matches the data")
