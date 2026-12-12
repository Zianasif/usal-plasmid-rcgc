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

# --- size bands
t = fig("fig_size_bands")
e = [0, 1e4, 5e4, 2e5, 1e6, 1e12]
for i in range(5):
    b = c[(c.size_bp >= e[i]) & (c.size_bp < e[i + 1])]
    r = t.iloc[i]
    ok("fig_size_bands", r.band, [r.plasmids, r.rcgc_per_mb, r.bgc_per_mb],
       [len(b), b.n_rcgc.sum() / b.mbp.sum(), b.n_bgc.sum() / b.mbp.sum()])
    ok("fig_size_bands", r.band + " CI (new bootstrap, 12%)", [r.rcgc_lo, r.rcgc_hi, r.bgc_lo, r.bgc_hi],
       np.r_[boot(b, "n_rcgc", "mbp"), boot(b, "n_bgc", "mbp")], tol=0.12, atol=0.05)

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
t = fig("fig_order_forest")
m = d("run2", "order_models_clustered.csv")
for panel, model, sec in [("rCGC rate", "A_rcgc_rate", "4 Q2 rate"), ("rCGC : BGC balance", "B_rcgc_bgc_balance", "4 Q2 balance")]:
    s = t[t.panel == panel].set_index("order")
    q = m[m.model == model].set_index("order").loc[s.index]
    ok("fig_order_forest", panel + ": RR, widest CI, p", s[["rr", "ci_lo_widest", "ci_hi_widest", "p_max"]],
       np.c_[q.rr, q.filter(like="lo_")[["lo_ptu", "lo_species", "lo_mob"]].min(axis=1),
             q[["hi_ptu", "hi_species", "hi_mob"]].max(axis=1), q[["p_ptu", "p_species", "p_mob"]].max(axis=1)])
    z = sc[sc.section == sec]
    ok("fig_order_forest", panel + ": refit by audit_size_control (0.1%)", s.rr,
       z[z.size_model == "linear"].set_index("term").rr.loc[s.index], tol=1e-3)
    ok("fig_order_forest", panel + ": worst Holm of 3 size models", s.holm_worst_of_3_size_models,
       z.groupby("term").holm.max().loc[s.index])

# --- substrates, from rule hits
t = fig("fig_substrate_matrix").set_index("order")
h = pc.assign(order=pc.accession.map(om)).groupby(["order", "category"]).size().unstack(fill_value=0).loc[t.index]
ok("fig_substrate_matrix", "rule hits per order", t.rule_hits, h.sum(axis=1))
ok("fig_substrate_matrix", "share by substrate class (table has 4 decimals)", t[h.columns], h.div(h.sum(axis=1), axis=0), tol=0, atol=6e-5)

# --- KofamScan states, from single calls
t = fig("fig_kofam_rules").set_index("rule")
k = d("rcgc_kofam_support.csv")
st = ["supported", "consistent", "silent", "contradicted"]
s = t[t.support != "uncurated"]
x = k[k.state.isin(st)]
x = pd.concat([x, x.assign(rule="All rule calls")]).groupby(["rule", "state"]).size().unstack(fill_value=0).loc[s.index]
ok("fig_kofam_rules", "state shares per rule, recounted (0.1 point)", s[["pct_" + v for v in st]],
   100 * x[st].div(x.sum(axis=1), axis=0), tol=0, atol=0.1)
ok("fig_kofam_rules", "calls per rule", s.n_rcgc, x.sum(axis=1))

# --- family spread and network, from clusters
t = fig("fig_family_spread")
b = d("run2", "bigscape_clusters.csv")
for cut in ["0.30", "0.50", "0.70"]:
    fam = b["fam_" + cut]
    for unit, col in [("x_species", "species_n"), ("x_genus", "genus"), ("x_taxfam", "tax_family"), ("x_order", "order"), ("x_mob", "primary_cluster_id")]:
        spans = b.groupby(fam)[col].nunique() >= 2
        sh = fam.map(spans).groupby(b.type).mean()
        r = t[(t.unit == unit) & np.isclose(t.cut, float(cut))].iloc[0]
        ok("fig_family_spread", "%s cutoff %s: rCGC, BGC share (0.3 points)" % (unit, cut), [r.rCGC, r.BGC], [sh["rCGC"], sh["BGC"]], tol=0, atol=0.003)
for nm in ["fig_network_host_order_top", "fig_network_host_order_all"]:
    b["fam_0.30"] = b["fam_0.30"].astype(str).str.replace("rCGC:", "")      # the network holds rCGC families only
    t = fig(nm).assign(family=lambda x: x.family.astype(str)).merge(b[b.type == "rCGC"][["bgc", "fam_0.30", "order"]], on="bgc", suffixes=("", "_b"))
    ok(nm, "family and host order of every node", [len(t), (t.order == t.order_b).mean(), (t.family == t["fam_0.30"]).mean()],
       [len(pd.read_csv(os.path.join(F, nm + ".csv"))), 1, 1])
    n = b[b.type == "rCGC"]["fam_0.30"].value_counts()
    ok(nm, "family sizes complete", t.family.value_counts().sort_index(), n[n.index.isin(t.family)].sort_index())

# --- mobility
t = fig("fig_mobility_forest")
q = t.merge(d("run2", "mobility_models.csv"), on=["model", "term"], suffixes=("", "_m"))
ok("fig_mobility_forest", "RR and widest CI", t.sort_values(["model", "term"])[["rr", "ci_lo_widest", "ci_hi_widest"]],
   (lambda z: np.c_[z.rr_m, z[["lo_ptu", "lo_species", "lo_mob"]].min(axis=1), z[["hi_ptu", "hi_species", "hi_mob"]].max(axis=1)])(q.sort_values(["model", "term"])))
t = fig("fig_mobility_share").set_index(["row", "class"])
for row, v in [("Plasmids", pd.Series(1.0, c.index)), ("DNA", c.mbp), ("rCGCs", c.n_rcgc), ("BGCs", c.n_bgc)]:
    g = v.groupby(c.predicted_mobility).sum()
    ok("fig_mobility_share", row + " by mobility class", t.loc[row].share.loc[g.index], 100 * g / g.sum())
t, q = fig("fig_mobility_share_transfer"), sc[sc.section == "5 Q5 transfer region"]
ok("fig_mobility_share_transfer", "conjugative RR by discount", t[["rr", "lo", "hi"]], q[["rr", "lo", "hi"]])

# --- host range
t = fig("fig_hostrange_lineages").set_index(["grade", "ptu"])
h = c[(c.size_bp >= 5e4) & c.host_range_rs.notna() & c.ptu_rs.notna()]
g = h.groupby(["host_range_rs", "ptu_rs"]).agg(n=("mbp", "size"), mb=("mbp", "sum"), r=("n_rcgc", "sum")).loc[t.index]
ok("fig_hostrange_lineages", "plasmids, rCGCs, rate per lineage", t[["plasmids", "rcgc", "rate"]], np.c_[g.n, g.r, g.r / g.mb])

# --- size leak
t = fig("fig_size_leak")
q = big[big.groupby("genus").n_rcgc.transform("sum") > 0].copy()
q["dec"], cuts = pd.qcut(np.log(q.mbp), 10, labels=False, retbins=True)
z = q[q.dec == 9].sort_values("accession")
t = t.sort_values("accession")
assert list(t.accession) == list(z.accession)
ok("fig_size_leak", "size, rCGCs, BGCs of the largest decile", t[["size_bp", "n_rcgc", "n_bgc"]], z[["size_bp", "n_rcgc", "n_bgc"]])
t = fig("fig_size_leak_deciles")
w, o = q[q.n_bgc > 0].groupby("dec").mbp.median(), q[q.n_bgc == 0].groupby("dec").mbp.median()
ok("fig_size_leak_deciles", "median-size ratio per decile", t.ratio, w / o)

# --- size-model figures: every row is a row of the audit table
key = ["section", "term", "variant", "size_model"]
t = fig("fig_size_ladder").merge(sc[sc.section == "1 Q1"], on=["term", "variant", "size_model"], suffixes=("", "_s"))
ok("fig_size_ladder", "27 estimates and CIs", np.c_[t[["rr", "lo", "hi", "p_max"]], [len(t)] * len(t)], np.c_[t[["rr_s", "lo_s", "hi_s", "p_max_s"]], [27] * len(t)])
t = fig("fig_claims_size_models")
z = sc[sc.size_model.isin(["linear", "quadratic", "spline6"]) & (sc.section != "5 Q5 transfer region")]
hit = [((z.size_model == r.size_model) & np.isclose(z.rr, r.rr, rtol=1e-5) & np.isclose(z.lo, r.lo, rtol=1e-5) & np.isclose(z.hi, r.hi, rtol=1e-5)).sum() for r in t.itertuples()]
ok("fig_claims_size_models", "each row found once in the audit table", hit, [1] * 30)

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
t = fig("fig_eps_megaplasmids")
em = d("eps", "eps_models.csv")
hit = [(np.isclose(em.est, r.rr, rtol=1e-5) & (em.tier == r.tier) & (em.section == r.section)).sum() >= 1 for r in t.itertuples()]
ok("fig_eps_megaplasmids", "each estimate found in eps_models.csv", hit, [1] * len(t))

# --- gene callers, KofamScan
t = fig("fig_checks")
x = c[["accession", "n_rcgc"]].merge(d("run1_rerun", "rcgc_counts_full.csv")[["accession", "n_rcgc"]], on="accession", suffixes=("_2", "_1"))
g = x.groupby(["n_rcgc_1", "n_rcgc_2"]).size().reset_index(name="n")
ok("fig_checks", "run 1 vs run 2 counts", t.sort_values(["run1", "run2"])[["run1", "run2", "plasmids"]], g)
t = fig("fig_checks_kofam").set_index("state")
g = k[k.state.isin(st)].state.value_counts()
ok("fig_checks_kofam", "KofamScan states", t[["calls", "share"]], np.c_[g.loc[t.index], 100 * g.loc[t.index] / g.sum()])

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
t = fig("fig_size_bands")
same("fig_size_bands", "band names", t.band, ["<10 kb", "10–50 kb", "50–200 kb", "200 kb–1 Mb", ">1 Mb"])
g = c.groupby(np.searchsorted([1e4, 5e4, 2e5, 1e6], c.size_bp, side="right"))
ok("fig_size_bands", "species, Mb, rCGCs, BGCs", t[["species", "mb", "rcgc", "bgc"]],
   np.c_[g.species.nunique(), g.mbp.sum(), g.n_rcgc.sum(), g.n_bgc.sum()])

t = fig("fig_order_map").set_index("order")
g = big.groupby("order")[["n_rcgc", "n_bgc"]].sum().loc[t.index]
ok("fig_order_map", "rCGC and BGC counts, all 17 orders", np.c_[t[["rcgc", "bgc"]], [len(t)] * len(t)], np.c_[g, [big.order.nunique()] * len(t)])
same("fig_order_map", "pole colour", t.pole, [{"Pseudomonadales": "catabolic pole", "Bacillales": "biosynthetic pole",
                                               "Streptomycetales": "biosynthetic pole"}.get(o, "other orders") for o in t.index])

t = fig("fig_order_forest")
ok("fig_order_forest", "plasmids per order", t.n, big.order.value_counts().loc[t.order])
for panel, q in t.groupby("panel"):
    q = q[q.p_max.notna()]
    ok("fig_order_forest", panel + ": Holm worked out again", q.holm, holm(q.p_max), tol=1e-4)

t = fig("fig_substrate_matrix")
same("fig_substrate_matrix", "taxonomic class of each order", t["class"], t.order.map(c.groupby("order")["class"].agg(lambda x: x.mode()[0])))

t = fig("fig_kofam_rules").set_index("rule")
q = d("rule_kofam_support.csv").set_index("rule")
same("fig_kofam_rules", "rules with >= 20 calls, and no others", sorted(set(t.index) - {"All rule calls"}), sorted(q.index[q.n_rcgc >= 20]))
same("fig_kofam_rules", "support label", t.support, ["all" if i == "All rule calls" else q.support[i] for i in t.index])
ok("fig_kofam_rules", "calls per rule, curated or not", t.n_rcgc.drop("All rule calls"), q.n_rcgc.loc[t.index.drop("All rule calls")])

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

lay = d("run2", "bigscape_rcgc_layout.nodes.csv").set_index("bgc")
for nm in ["fig_network_host_order_top", "fig_network_host_order_all"]:
    t = fig(nm)
    q = b.set_index("bgc").loc[t.bgc]
    same(nm, "genus and rule of every node", list(t.genus) + list(t.label), list(q.genus) + list(q.label))
    ok(nm, "node positions are the stored layout", t[["x", "y"]], lay.loc[t.bgc][["x", "y"]], tol=S6)

t = fig("fig_mobility_forest")
q = d("run2", "mobility_models.csv").set_index(["model", "term"]).loc[list(zip(t.model, t.term))]
ok("fig_mobility_forest", "n and largest p", t[["n", "p_max"]], np.c_[q.n, q[["p_ptu", "p_species", "p_mob"]].max(axis=1)])
main = t.model.isin(["A rCGC", "B BGC", "C balance"])
ok("fig_mobility_forest", "Holm over the 6 main tests; none elsewhere", np.r_[t[main].holm_over_6_main, t[~main].holm_over_6_main.notna().sum(), main.sum()],
   np.r_[holm(t[main].p_max), 0, 6], tol=1e-4)
t = fig("fig_mobility_share")
v = {"Plasmids": pd.Series(1.0, c.index), "DNA": c.mbp, "rCGCs": c.n_rcgc, "BGCs": c.n_bgc}
ok("fig_mobility_share", "totals by mobility class", t.total, [v[r.row][c.predicted_mobility == r["class"]].sum() for _, r in t.iterrows()], tol=S6)
same("fig_mobility_share", "panel name", t.panel, ["a"] * 12)
t, q = fig("fig_mobility_share_transfer"), sc[sc.section == "5 Q5 transfer region"]
ok("fig_mobility_share_transfer", "kb, n, p, share of the deficit explained", t[["kb_discounted", "n", "p_max", "share_explained"]],
   np.c_[[0, 10, 20, 30, 40], q.n, q.p_max, 1 - np.log(q.rr) / np.log(q.rr.iloc[0])], tol=1e-4, atol=1e-5)
same("fig_mobility_share_transfer", "the audit rows are in that order", [int("".join(ch for ch in x if ch.isdigit())) for x in q.variant], [0, 10, 20, 30, 40])

t = fig("fig_hostrange_lineages")
g = h.groupby(["host_range_rs", "ptu_rs"]).mbp.sum()
ok("fig_hostrange_lineages", "Mb per lineage, all 145 lineages", np.r_[t.mb, len(t)], np.r_[g.loc[list(zip(t.grade, t.ptu))], len(g)], tol=S6)

t = fig("fig_size_leak").sort_values("accession")
q = big[big.groupby("genus").n_rcgc.transform("sum") > 0].copy()
q["dec"], cuts = pd.qcut(np.log(q.mbp), 10, labels=False, retbins=True)
z = q[q.dec == 9].sort_values("accession")
ok("fig_size_leak", "size in Mb", t[["size_bp", "mb"]], np.c_[z.size_bp, z.size_bp / 1e6], tol=S6)
same("fig_size_leak", "colour group", t.bgc, np.where(z.n_bgc > 0, "with a BGC", "without a BGC"))
t = fig("fig_size_leak_deciles")
w, o = q[q.n_bgc > 0].groupby("dec").mbp, q[q.n_bgc == 0].groupby("dec").mbp
ok("fig_size_leak_deciles", "counts, medians and limits per decile", t.drop(columns="ratio"),
   np.c_[np.arange(1, 11), w.size(), o.size(), w.median(), o.median(), np.exp(cuts[:-1]), np.exp(cuts[1:])], tol=S6)

t = fig("fig_size_ladder")
q = sc[sc.section == "1 Q1"].set_index(["term", "variant", "size_model"]).loc[list(zip(t.term, t.variant, t.size_model))]
ok("fig_size_ladder", "n and fit of each model", t[["n", "dqaic"]], q[["n", "dqaic"]], tol=S6)
same("fig_size_ladder", "panel names", t.panel, ["c  BGCs, given an rCGC" if a.startswith("BGC") else "a  rCGCs, given a BGC" if v == "all clusters" else
                                                  "b  Shared DNA removed" for a, v in zip(t.term, t.variant)])

BAL, RATE, MOB, CAR = "Balance, rCGC:BGC", "rCGC rate vs Rhizobiales", "rCGC rate vs non-mobilizable", "rCGC rate, carrier vs non-carrier"
spec = {"Pseudomonadales vs Streptomycetales": (BAL, "4 Q2 poles", "Pseudomonadales vs Streptomycetales"),
        "Pseudomonadales vs Bacillales": (BAL, "4 Q2 poles", "Pseudomonadales vs Bacillales"),
        "rCGC vs BGC families (odds ratio)": ("Spread across bacterial families", "6 Q6 spread (odds ratio)", "x_taxfam c0.30"),
        "Bacillales": (RATE, "4 Q2 rate", "Bacillales"), "Enterobacterales": (RATE, "4 Q2 rate", "Enterobacterales"),
        "Lactobacillales": (RATE, "4 Q2 rate", "Lactobacillales"), "Conjugative": (MOB, "5 Q5", "conjugative"),
        "Mobilizable": (MOB, "5 Q5", "mobilizable"), "Plasmid carries a BGC": (CAR, "1 Q1", "rCGC count ~ carries a BGC"),
        "Plasmid carries EPS": (CAR, "2 Q7", "rCGC count ~ carries EPS")}
t = fig("fig_claims_size_models")
same("fig_claims_size_models", "ten claims, three size models each", sorted(zip(t.label, t.size_model)),
     sorted((l, m_) for l in spec for m_ in ("linear", "quadratic", "spline6")))
want, sig = [], []
for r in t.itertuples():
    grp, sec, term = spec.get(r.label, ("?", "?", "?"))
    q = sc[(sc.section == sec) & (sc.size_model == r.size_model) & sc.variant.isin(["all clusters", "all EPS calls"])]
    q = q.assign(h=holm(q.p_max) if len(q) and sec[0] in "46" else np.nan)
    q = q[q.term == term]
    row = q.iloc[0] if len(q) == 1 else pd.Series(dtype=float, index=["n", "rr", "lo", "hi", "p_max", "h"])
    want.append(row[["n", "rr", "lo", "hi", "p_max", "h"]].astype(float).values)
    sig.append((row.h if sec[0] in "46" else 6 * row.p_max if sec == "5 Q5" else row.p_max) < 0.05)      # Q5: 6 tests, smallest p
ok("fig_claims_size_models", "label to estimate, n, p, Holm worked out again", t[["n", "rr", "lo", "hi", "p_max", "holm"]], want, tol=1e-4)
same("fig_claims_size_models", "group names", t.group, [spec.get(l, ("?",))[0] for l in t.label])
same("fig_claims_size_models", "fill flag", t.sig, sig)

t = fig("fig_eps_size_models")
q = sc[sc.section == "2 Q7"].set_index(["variant", "size_model"])
q = q.loc[[({"all calls": "all EPS calls", "named types": "strict EPS calls"}.get(a), m_) for a, m_ in zip(t.tier, t.size_model)]]
ok("fig_eps_size_models", "n and p (p decides the fill)", t[["n", "p_max"]], q[["n", "p_max"]])

t = fig("fig_eps_megaplasmids")
ALL, SUB = "Plasmids ≥ 50 kb", "Without plasmids > 1 Mb"
name = {(ALL, "rCGCs on plasmids carrying EPS"): ("4 co-occurrence", "rCGC ~ any EPS"), (SUB, "rCGCs on plasmids carrying EPS"): ("7 sensitivity <=1 Mb", "rCGC ~ any EPS, 50 kb-1 Mb")}
for k_ in ("mobilizable", "conjugative"):
    name[(ALL, "EPS on %s plasmids" % k_)] = ("6 mobility", k_ + " (transfer region 0 kb discounted)")
    name[(SUB, "EPS on %s plasmids" % k_)] = ("7 sensitivity <=1 Mb", k_ + ", mobility, 50 kb-1 Mb, order FE")
want, secs = [], []
for r in t.itertuples():
    sec, term = name.get((r.population, r.test), ("?", "?"))
    q = em[(em.section == sec) & (em.term == term) & (em.tier == r.tier)]
    secs.append(sec)
    want.append([q.est.iloc[0], q[["lo_ptu", "lo_species", "lo_mob"]].min(axis=1).iloc[0], q[["hi_ptu", "hi_species", "hi_mob"]].max(axis=1).iloc[0],
                 q[["p_ptu", "p_species", "p_mob"]].max(axis=1).iloc[0], q.holm.iloc[0], q.n.iloc[0]] if len(q) == 1 else [np.nan] * 6)
ok("fig_eps_megaplasmids", "label to estimate, widest CI, p, Holm, n", t[["rr", "ci_lo_widest", "ci_hi_widest", "p_max", "holm_within_family", "n"]], want)
same("fig_eps_megaplasmids", "section names", t.section, secs)

t = fig("fig_checks")
same("fig_checks", "same-count flag", t.same, t.run1 == t.run2)

allf = {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(F, "fig_*.csv"))}
print("\nfigure tables checked: %d of %d%s" % (len(seen & allf), len(allf), "" if allf <= seen else "; NOT CHECKED: " + ", ".join(sorted(allf - seen))))
noimg = [n for n in {os.path.basename(p)[:-4] for p in glob.glob(os.path.join(F, "fig_*.png"))} if n not in allf]
if bad or noimg or not allf <= seen:
    sys.exit("FAILED: %s %s" % (bad, noimg))
print("every column of every figure table matches the data")
