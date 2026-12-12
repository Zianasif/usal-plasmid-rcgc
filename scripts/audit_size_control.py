#!/usr/bin/env python3
"""Audit 3: does each size-adjusted claim survive a better size control?

Written 2026-12-12. audit_statistics.py showed that the published numbers reproduce. That
does not test the model behind them. Q1's coupling (rCGC count on plasmids carrying a BGC,
RR 1.65) was fitted with size as ten deciles, and the top decile spans 0.45-2.66 Mb. Both
cluster types rise with size inside it, so size can still leak into the estimate. This
script refits every size-adjusted claim under a ladder of size models and reports them all;
no single one is picked.

Population and errors as everywhere else: plasmids >= 50 kb, orders with >= 40 of them,
Poisson QMLE, SEs clustered on PTU, host species and MOB cluster; p_max is the largest of
the three p-values, the CI shown is the widest of the three.

 1  Q1: rCGC count ~ any BGC, and the reverse, genus FE, 9 size models. Repeated with the
    clusters that share DNA removed (an rCGC core overlapping a BGC region), from the
    outcome only and from both sides. QAIC ranks the size models.
 2  Q7: rCGC count ~ any EPS region, same ladder.
 3  Is a term really confined to plasmids > 1 Mb? Tested as an interaction, because
    "significant above, not below" is not a test of a difference.
 4  Q2: order rate, balance and pole contrasts under linear / quadratic / spline size,
    each with its own Holm correction.
 5  Q5: mobility terms under the same three size models, and how much of the conjugative
    deficit a discounted transfer region explains.
 6  Q6: rCGC vs BGC family spread under the same three (SEs also clustered on family).
 7  Q7: EPS rate by order and mobility class under the same three, both tiers.

usage: audit_size_control.py [run2|run2_nocontra|run2_anchor]      default run2

The two KofamScan-filtered sets (scripts/kofam_support.py, run_analyses.sh) go through the same
models, minus section 7 and the EPS part of section 3, where no rCGC enters. A claim should hold there too.

Reads derived/ only. Writes derived/audit/size_control.csv (every estimate) and
derived/audit/audit_size_control.txt (this report); for a filtered set, both names end in the
run name.
"""
import os
import re
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import dmatrix
from statsmodels.stats.multitest import multipletests

from usal_paths import REPO

warnings.filterwarnings("ignore")
RUN = sys.argv[1] if len(sys.argv) > 1 else "run2"
N_RCGC = {"run2": 1507, "run2_nocontra": 1343, "run2_anchor": 1178}[RUN]
TAG = "" if RUN == "run2" else "_" + RUN
D = os.path.join(REPO, "derived")
OUT = os.environ.get("USAL_AUDIT_OUT") or os.path.join(D, "audit")
R = lambda *p: pd.read_csv(os.path.join(D, *p))
CL = ["ptu", "species", "mob"]
REF = "Rhizobiales"
LADDER = ["linear", "quadratic", "cubic", "spline4", "spline6", "spline8", "deciles", "bins20", "deciles+linear"]
rows, rep = [], open(os.path.join(OUT, "audit_size_control%s.txt" % TAG), "w")


def say(s=""):
    print(s)
    rep.write(s + "\n")


# ------------------------------------------------------------------ data
c = R(RUN, "rcgc_counts_full.csv")
c = c[c.n_rcgc.notna()].copy()
c = c.merge(R("mobsuite_typing.csv")[["accession", "predicted_mobility", "primary_cluster_id"]], on="accession", how="left")
c = c.merge(R("eps", "eps_counts.csv")[["accession", "n_eps_loose", "n_eps_strict"]], on="accession", how="left")
c["lm"] = np.log(c.size_bp / 1e6)
c["mega"] = (c.size_bp > 1e6).astype(float)
c["ptu"] = c.ptu_rs.where(c.ptu_rs.notna(), "solo:" + c.accession)
c["mob"] = c.primary_cluster_id.where(c.primary_cluster_id.notna(), "solo:" + c.accession)

# clusters of the two types that share DNA: an rCGC rule core overlapping a 2023 BGC region
pc, bg = R(RUN, "rcgc_protoclusters.csv"), R("bgc_regions_2023.csv")
parts = lambda s, t, L: [(s, t)] if s <= t else [(s, L), (0, t)]      # a core may wrap the origin
biv = {a: list(zip(g.orig_start, g.orig_end)) for a, g in bg.groupby("accession")}
riv = {a: list(zip(g.core_start, g.core_end, g.size_bp)) for a, g in pc.groupby("accession")}
pc["hit"] = [any(min(y, v) > max(x, u) for x, y in biv.get(a, []) for u, v in parts(s, t, L))
             for a, s, t, L in zip(pc.accession, pc.core_start, pc.core_end, pc.size_bp)]
bg["hit"] = [any(min(y, v) > max(x, u) for s, t, L in riv.get(a, []) for u, v in parts(s, t, L))
             for a, x, y in zip(bg.accession, bg.orig_start, bg.orig_end)]
shared_r = pc.groupby(["accession", "region"]).hit.any()
c["rcgc_own"] = c.n_rcgc - c.accession.map(shared_r.groupby(level=0).sum()).fillna(0)
c["bgc_own"] = c.n_bgc - c.accession.map(bg.groupby("accession").hit.sum()).fillna(0)
assert (c.rcgc_own >= 0).all() and (c.bgc_own >= 0).all() and len(shared_r) == N_RCGC and len(bg) == 1560

big = c[c.size_bp >= 50e3].groupby("order").filter(lambda g: len(g) >= 40).reset_index(drop=True)


# ------------------------------------------------------------------ models
def size_terms(q, kind):
    z = q.lm - q.lm.mean()
    bins = lambda k: pd.get_dummies(pd.qcut(q.lm, k, labels=False), prefix="z", dtype=float).iloc[:, 1:]
    if kind in ("linear", "quadratic", "cubic"):
        return pd.DataFrame({"z%d" % i: z ** i for i in range(1, {"linear": 1, "quadratic": 2, "cubic": 3}[kind] + 1)})
    if kind == "deciles":
        return bins(10)
    if kind == "bins20":
        return bins(20)
    if kind == "deciles+linear":
        return bins(10).assign(z1=z)
    df = int(kind.replace("spline", ""))      # natural cubic regression spline
    return pd.DataFrame(np.asarray(dmatrix("cr(x, df=%d) - 1" % df, {"x": q.lm}))[:, 1:], index=q.index).add_prefix("s")


def fit3(y, X, q):
    return {k: sm.GLM(y, X, family=sm.families.Poisson()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(q[k])[0]}) for k in CL}


def record(section, term, size, f, name, n, variant="all clusters"):
    r = {"section": section, "term": term, "variant": variant, "size_model": size, "n": n,
         "rr": float(np.exp(f["ptu"].params[name]))}
    for k in CL:
        lo, hi = np.exp(f[k].conf_int().loc[name].values)
        r["lo_" + k], r["hi_" + k], r["p_" + k] = lo, hi, f[k].pvalues[name]
    r["lo"], r["hi"] = min(r["lo_" + k] for k in CL), max(r["hi_" + k] for k in CL)
    r["p_max"] = max(r["p_" + k] for k in CL)
    rows.append(r)
    return r


line = lambda r: "RR %5.2f  (%.2f-%.2f)  p_max %-8.2g %s" % (r["rr"], r["lo"], r["hi"], r["p_max"],
                                                           "" if r["p_max"] < 0.05 else "n.s.")


def carries(y, x, size, frame=big):
    """count y ~ carries >= 1 of x, genus FE (genera where y occurs), size model."""
    q = frame[frame.groupby("genus")[y].transform("sum") > 0].reset_index(drop=True)
    X = pd.concat([pd.get_dummies(q.genus.astype(str), prefix="g", dtype=float).iloc[:, 1:], size_terms(q, size)], axis=1)
    X = sm.add_constant(X)
    X["t"] = (q[x] > 0).astype(float)
    return fit3(q[y].values.astype(float), X, q), q, X


def spread_design(G, y, size):
    """bigscape_families.py's S2b design: type, mobility, size, domain types, pooled order FE."""
    m = pd.DataFrame({"o": G.order, "y": y}).groupby("o").y.agg(["mean", "size"])
    keep = m[(m["size"] >= 30) & (m["mean"] > 0) & (m["mean"] < 1)].index
    o = G.order.where(G.order.isin(keep), "Other")
    X = pd.concat([G[["rcgc", "conj", "mobz", "log_ndom"]].astype(float), size_terms(G, size),
                   pd.get_dummies(o, dtype=float).drop(columns=[o.value_counts().index[0]])], axis=1)
    return sm.add_constant(X)


if TAG:
    say("KofamScan-filtered set %s: %d of 1,507 rCGCs kept" % (RUN, N_RCGC))
say("Size control audit, %d plasmids >= 50 kb in %d orders. CI = widest of PTU / species / MOB clustering."
    % (len(big), big.order.nunique()))
q1pop = big[big.groupby("genus").n_rcgc.transform("sum") > 0]      # the Q1 model's own plasmids
dec, edges = pd.qcut(q1pop.lm, 10, labels=False, retbins=True)
say("Q1 population %d. Size decile edges, Mb: " % len(q1pop) + ", ".join("%.3g" % x for x in np.exp(edges)))
top = q1pop[dec == 9]
say("Inside the top decile (%d plasmids), median size: %.2f Mb with a BGC, %.2f Mb without"
    % (len(top), top[top.n_bgc > 0].size_bp.median() / 1e6, top[top.n_bgc == 0].size_bp.median() / 1e6))
say("Shared DNA: %d of %d rCGC regions have a core overlapping a BGC region; %d of %d BGC regions overlap an rCGC core"
    % (shared_r.sum(), len(shared_r), bg.hit.sum(), len(bg)))

say("\n=== 1. Q1: one cluster type given the other, genus FE ===")
for y, x, yo, xo, term in [("n_rcgc", "n_bgc", "rcgc_own", "bgc_own", "rCGC count ~ carries a BGC"),
                           ("n_bgc", "n_rcgc", "bgc_own", "rcgc_own", "BGC count ~ carries an rCGC")]:
    for variant, yy, xx in [("all clusters", y, x), ("shared DNA removed from outcome", yo, x),
                            ("shared DNA removed from both", yo, xo)]:
        say("\n   %s, %s" % (term, variant))
        fitq = {}
        for s in LADDER:
            f, q, X = carries(yy, xx, s)
            r = record("1 Q1", term, s, f, "t", len(q), variant)
            fitq[s] = (r, f["ptu"].deviance, X.shape[1], f["ptu"].pearson_chi2 / f["ptu"].df_resid)
        phi = fitq["spline8"][3]
        best = min(d / phi + 2 * k for _, d, k, _ in fitq.values())
        for s in LADDER:
            r, d, k, _ = fitq[s]
            r["dqaic"] = d / phi + 2 * k - best
            say("     %-15s %-48s dQAIC %5.1f" % (s, line(r), r["dqaic"]))

say("\n=== 2. Q7: rCGC count given an EPS region, genus FE ===")
ee = big[big.n_eps_loose.notna()].reset_index(drop=True)
eb = c[(c.size_bp >= 50e3) & c.n_eps_loose.notna()].reset_index(drop=True)     # eps_analysis.py section 4: every order
for x, tier in [("n_eps_loose", "all EPS calls"), ("n_eps_strict", "strict EPS calls")]:
    say("\n   rCGC count ~ carries EPS, %s" % tier)
    for s in LADDER:
        f, q, _ = carries("n_rcgc", x, s, eb)
        say("     %-15s %s" % (s, line(record("2 Q7", "rCGC count ~ carries EPS", s, f, "t", len(q), tier))))

say("\n=== 3. is the effect confined to plasmids > 1 Mb? (interaction) ===")
for x, lab in [("n_bgc", "rCGC count ~ carries a BGC"), ("n_eps_loose", "rCGC count ~ carries EPS, all"),
               ("n_eps_strict", "rCGC count ~ carries EPS, strict")]:
    q = ee if x == "n_bgc" else eb
    q = q[q.groupby("genus").n_rcgc.transform("sum") > 0].reset_index(drop=True)
    X = pd.concat([pd.get_dummies(q.genus.astype(str), prefix="g", dtype=float).iloc[:, 1:], size_terms(q, "deciles")], axis=1)
    X = sm.add_constant(X)
    t = (q[x] > 0).astype(float)
    X["t"], X["mega"], X["t_x_mega"] = t, q.mega, t * q.mega
    f = fit3(q.n_rcgc.values.astype(float), X, q)
    for nm, lb in [("t", "RR at 50 kb-1 Mb"), ("t_x_mega", "RR above / RR below 1 Mb")]:
        say("   %-34s %-26s %s" % (lab, lb, line(record("3 interaction", lab, "deciles", f, nm, len(q), lb))))
for y, lab in [("n_eps_loose", "EPS count, all"), ("n_eps_strict", "EPS count, strict")] if not TAG else []:
    q = ee[ee.predicted_mobility.notna()]
    q = q[q.groupby("order")[y].transform("sum") > 0].reset_index(drop=True)
    X = sm.add_constant(pd.get_dummies(q.order, dtype=float).iloc[:, 1:])
    X["lm"], X["mega"] = q.lm, q.mega
    for k in ["conjugative", "mobilizable"]:
        X[k] = (q.predicted_mobility == k).astype(float)
        X[k + "_x"] = X[k] * q.mega
    f = fit3(q[y].values.astype(float), X, q)
    for k in ["mobilizable", "conjugative"]:
        for nm, lb in [(k, "RR at 50 kb-1 Mb"), (k + "_x", "RR above / RR below 1 Mb")]:
            say("   %-34s %-26s %s" % (lab + ", " + k, lb, line(record("3 interaction", lab + ", " + k, "linear", f, nm, len(q), lb))))

say("\n=== 4. Q2: orders vs Rhizobiales, and the poles, by size model (Holm within each model) ===")
zr = [o for o, s in big.groupby("order") if s.n_rcgc.sum() == 0]
zb = [o for o, s in big.groupby("order") if s.n_bgc.sum() == 0]
A = big[~big.order.isin(zr)].reset_index(drop=True)
B = big[~big.order.isin(zr + zb)].reset_index(drop=True)
POLES = [("Pseudomonadales", o) for o in ["Bacillales", "Streptomycetales", "Enterobacterales"]]
fitA = {}
for s in ["linear", "quadratic", "spline6"]:
    X = sm.add_constant(pd.concat([pd.get_dummies(A.order, dtype=float).drop(columns=[REF]), size_terms(A, s)], axis=1))
    f = fit3(A.n_rcgc.values.astype(float), X, A)
    fitA[s] = (f["ptu"].deviance, X.shape[1], f["ptu"].pearson_chi2 / f["ptu"].df_resid)
    ra = [record("4 Q2 rate", o, s, f, o, len(A)) for o in sorted(A.order.unique()) if o != REF]
    S = size_terms(B, s)
    O = pd.get_dummies(B.order, dtype=float).drop(columns=[REF])
    top_, bot = [pd.concat([pd.DataFrame({"const": 1.0, "is_r": i}, index=B.index), S, (S * i).add_prefix("r_"),
                            O, (O * i).add_prefix("ratio:")], axis=1) for i in (1.0, 0.0)]
    XB = pd.concat([top_, bot], ignore_index=True)
    LB = pd.concat([B, B], ignore_index=True)
    fb = fit3(np.r_[B.n_rcgc.values, B.n_bgc.values].astype(float), XB, LB)
    rb = [record("4 Q2 balance", o, s, fb, "ratio:" + o, len(B)) for o in O.columns]
    for fam in (ra, rb):
        for r, h in zip(fam, multipletests([r["p_max"] for r in fam], method="holm")[1]):
            r["holm"] = h
    rc = []
    for a, b in POLES:
        v = np.zeros(XB.shape[1])
        v[XB.columns.get_loc("ratio:" + a)], v[XB.columns.get_loc("ratio:" + b)] = 1, -1
        r = {"section": "4 Q2 poles", "term": "%s vs %s" % (a, b), "variant": "all clusters", "size_model": s, "n": len(B),
             "rr": float(np.exp(v @ fb["ptu"].params.values))}
        for k in CL:
            t = fb[k].t_test(v)
            lo, hi = np.exp(np.ravel(t.conf_int()))
            r["lo_" + k], r["hi_" + k], r["p_" + k] = lo, hi, float(np.ravel(t.pvalue)[0])
        r["lo"], r["hi"] = min(r["lo_" + k] for k in CL), max(r["hi_" + k] for k in CL)
        r["p_max"] = max(r["p_" + k] for k in CL)
        rows.append(r)
        rc.append(r)
    for r, h in zip(rc, multipletests([r["p_max"] for r in rc], method="holm")[1]):
        r["holm"] = h
    say("\n   size: %s" % s)
    for fam, lab in [(ra, "rate"), (rb, "balance"), (rc, "pole")]:
        for r in sorted(fam, key=lambda r: r["p_max"]):
            if r["p_max"] < 0.05:
                say("     %-8s %-36s %s Holm %-8.2g %s" % (lab, r["term"], line(r), r["holm"], "holds" if r["holm"] < 0.05 else "lost"))

aic = {s: d / fitA["spline6"][2] + 2 * k for s, (d, k, _) in fitA.items()}
say("\n   rate model fit, dQAIC (0 = best): " + ", ".join("%s %.1f" % (s, v - min(aic.values())) for s, v in aic.items()))
sec4 = pd.DataFrame([r for r in rows if r["section"].startswith("4 ")])
piv = sec4.pivot_table(index=["section", "term"], columns="size_model", values="holm", sort=False)
say("   holds under all three size models: " + "; ".join("%s (%s)" % (t, k.split()[-1]) for k, t in piv.index[(piv < 0.05).all(axis=1)]))
say("   depends on the size model: " + "; ".join("%s (%s)" % (t, k.split()[-1]) for k, t in piv.index[(piv < 0.05).any(axis=1) & ~(piv < 0.05).all(axis=1)]))

say("\n=== 5. Q5: rCGC rate by mobility class, order FE ===")
M = A[A.predicted_mobility.notna()].reset_index(drop=True)
conj = (M.predicted_mobility == "conjugative").astype(float)
for s in ["linear", "quadratic", "spline6"]:
    X = sm.add_constant(pd.concat([pd.get_dummies(M.order, dtype=float).iloc[:, 1:], size_terms(M, s)], axis=1))
    X["conjugative"], X["mobilizable"] = conj, (M.predicted_mobility == "mobilizable").astype(float)
    f = fit3(M.n_rcgc.values.astype(float), X, M)
    for k in ["conjugative", "mobilizable"]:
        say("   size %-10s %-12s %s" % (s, k, line(record("5 Q5", k, s, f, k, len(M)))))
base = None
for kb in (0, 10, 20, 30, 40):
    X = sm.add_constant(pd.get_dummies(M.order, dtype=float).iloc[:, 1:])
    X["conjugative"], X["mobilizable"] = conj, (M.predicted_mobility == "mobilizable").astype(float)
    X["lm"] = np.log((M.size_bp - kb * 1e3 * conj) / 1e6)
    r = record("5 Q5 transfer region", "conjugative", "linear", fit3(M.n_rcgc.values.astype(float), X, M),
               "conjugative", len(M), "%d kb discounted" % kb)
    base = base or np.log(r["rr"])
    r["share_explained"] = 1 - np.log(r["rr"]) / base
    say("   transfer region %2d kb discounted     %s explains %.0f%% of the log deficit" % (kb, line(r), 100 * r["share_explained"]))

say("\n=== 6. Q6: family spread, rCGC vs BGC, cluster-level logit, by size model (15 tests, Holm) ===")
G = R(RUN, "bigscape_clusters.csv")
G["lm"] = G.log_mb
G["species"], G["ptu"], G["mob"] = G.species_n, G.cl_ptu, G.cl_mob
for s in ["linear", "quadratic", "spline6"]:
    fam = []
    for cut in ["0.30", "0.50", "0.70"]:
        for o in ["x_species", "x_genus", "x_taxfam", "x_order", "x_mob"]:
            y = G["%s_%s" % (o, cut)].astype(float)
            X = spread_design(G, y, s)
            G["fam"] = G["fam_" + cut]
            f = {k: sm.GLM(y.values, X, family=sm.families.Binomial()).fit(
                cov_type="cluster", cov_kwds={"groups": pd.factorize(G[k])[0]}) for k in CL + ["fam"]}
            r = record("6 Q6 spread (odds ratio)", "%s c%s" % (o, cut), s, f, "rcgc", len(G))
            lo, hi = np.exp(f["fam"].conf_int().loc["rcgc"].values)
            r["lo_fam"], r["hi_fam"], r["p_fam"] = lo, hi, f["fam"].pvalues["rcgc"]
            r["lo"], r["hi"], r["p_max"] = min(r["lo"], lo), max(r["hi"], hi), max(r["p_max"], r["p_fam"])
            fam.append(r)
    say("\n   size: %s" % s)
    for r, h in zip(fam, multipletests([r["p_max"] for r in fam], method="holm")[1]):
        r["holm"] = h
        say("     %-16s %s Holm %-8.2g %s" % (r["term"], line(r).replace("RR", "OR"), h, "holds" if h < 0.05 else ""))

if not TAG:
    say("\n=== 7. Q7: EPS rate by order and by mobility class, by size model (Holm within each family) ===")
for s in ["linear", "quadratic", "spline6"] if not TAG else []:
    rm = []
    for y, tier in [("n_eps_loose", "all EPS calls"), ("n_eps_strict", "strict EPS calls")]:
        q = ee[ee.groupby("order")[y].transform("sum") > 0].reset_index(drop=True)
        X = sm.add_constant(pd.concat([pd.get_dummies(q.order, dtype=float).drop(columns=[REF]), size_terms(q, s)], axis=1))
        f = fit3(q[y].values.astype(float), X, q)
        ro = [record("7 Q7 EPS rate", o, s, f, o, len(q), tier) for o in sorted(q.order.unique()) if o != REF]
        qm = q[q.predicted_mobility.notna()].reset_index(drop=True)
        X = sm.add_constant(pd.concat([pd.get_dummies(qm.order, dtype=float).drop(columns=[REF]), size_terms(qm, s)], axis=1))
        for k in ["conjugative", "mobilizable"]:
            X[k] = (qm.predicted_mobility == k).astype(float)
        f = fit3(qm[y].values.astype(float), X, qm)
        rm += [record("7 Q7 EPS mobility", k, s, f, k, len(qm), tier) for k in ["conjugative", "mobilizable"]]
        for r, h in zip(ro, multipletests([r["p_max"] for r in ro], method="holm")[1]):
            r["holm"] = h
        say("\n   %s by order, size: %s" % (tier, s))
        for r in sorted(ro, key=lambda r: r["p_max"]):
            if r["p_max"] < 0.05:
                say("     %-20s %s Holm %-8.2g %s" % (r["term"], line(r), r["holm"], "holds" if r["holm"] < 0.05 else ""))
    for r, h in zip(rm, multipletests([r["p_max"] for r in rm], method="holm")[1]):
        r["holm"] = h
    say("\n   by mobility class, size: %s (Holm over these 4)" % s)
    for r in rm:
        say("     %-12s %-17s %s Holm %-8.2g %s" % (r["term"], r["variant"], line(r), r["holm"], "holds" if r["holm"] < 0.05 else ""))

# the linear fits must be the published ones
def same(a, b, lab):
    assert abs(a - b) < 0.006 * max(1, abs(b)), (lab, a, b)
pick = lambda sec, term, s, v="all clusters": next(r for r in rows if (r["section"], r["term"], r["size_model"], r["variant"]) == (sec, term, s, v))
om = R(RUN, "order_models_clustered.csv").set_index(["model", "order"]).rr
for o in ("Bacillales", "Enterobacterales", "Lactobacillales"):
    same(pick("4 Q2 rate", o, "linear")["rr"], om[("A_rcgc_rate", o)], o)
same(pick("4 Q2 balance", "Pseudomonadales", "linear")["rr"], om[("B_rcgc_bgc_balance", "Pseudomonadales")], "balance")
same(pick("4 Q2 poles", "Pseudomonadales vs Bacillales", "linear")["rr"], om[("B_contrast", "Pseudomonadales vs Bacillales")], "pole")
mm = R(RUN, "mobility_models.csv").set_index(["model", "term"]).rr
same(pick("5 Q5", "conjugative", "linear")["rr"], mm[("A rCGC", "conjugative")], "conjugative")
bs = R(RUN, "bigscape_stats.csv")
for o in ("x_taxfam c0.30", "x_genus c0.50"):
    same(pick("6 Q6 spread (odds ratio)", o, "linear")["rr"], bs[(bs.section == "S2b") & (bs["item"] == o + " base")]["or"].iloc[0], o)
if not TAG:
    em = R("eps", "eps_models.csv")
    same(pick("7 Q7 EPS rate", "Bacillales", "linear", "all EPS calls")["rr"],
         em[(em.section == "3 order rate") & (em.tier == "all") & (em.term == "Bacillales")].est.iloc[0], "EPS Bacillales")
    for tier in ("all", "strict"):
        same(pick("2 Q7", "rCGC count ~ carries EPS", "deciles", tier + " EPS calls")["rr"],
             em[(em.section == "4 co-occurrence") & (em.tier == tier) & (em.term == "rCGC ~ any EPS")].est.iloc[0], "EPS deciles " + tier)
    q1 = re.findall(r"(?:rCGC ~ BGC|BGC ~ rCGC)  n=\d+  carries >= 1 of the other type: RR (\d\.\d\d)", open(os.path.join(D, "audit", "audit_statistics.txt")).read())
    for term, want in zip(["rCGC count ~ carries a BGC", "BGC count ~ carries an rCGC"], q1):
        same(pick("1 Q1", term, "deciles")["rr"], float(want), term)
    assert len(q1) == 2
say("\nCheck: refits under the original size model reproduce the published estimates (%d terms, all within 0.6%%)." % (8 if TAG else 13))

t = pd.DataFrame(rows)
t.to_csv(os.path.join(OUT, "size_control%s.csv" % TAG), index=False, float_format="%.6g")
say("\nwrote derived/audit/size_control%s.csv (%d estimates)" % (TAG, len(t)))
rep.close()
