"""Audit 2: are the significance claims in FINDINGS as strong as stated?

Written 2026-12-11. Three checks the existing scripts do not make. Reads only derived/
tables of one run (USAL_DERIVED, default derived/run2), writes nothing but its report.

1. MULTIPLE TESTING. Each family of tests (13 order rate terms, 12 order balance terms,
   the pole contrasts, the mobility terms, the BiG-SCAPE spread outcomes) is a set of
   simultaneous tests, and no correction was applied. Here: Holm (family-wise) and
   Benjamini-Hochberg (FDR) on the LARGEST p over the clustering schemes, which is the
   p the project already uses to call a term robust.

2. FEW CLUSTERS. Cluster-robust (sandwich) SEs are only trustworthy when each tested
   term is carried by enough independent clusters. An order dummy is identified only by
   that order's clusters: Xanthomonadales has 9 host species, Clostridiales 18. With few
   clusters the sandwich under-states the SE and p is too small. Check: a species-level
   pairs bootstrap, stratified by order (each order's species resampled with
   replacement, every plasmid of a drawn species kept), percentile 95% CI over 1,999
   refits. A term the bootstrap CI does not separate from 1 is flagged.

3. Q1 STATED AS AN ESTIMATE. "Independent" rests on near-zero correlations within
   strata, with no interval. A null claim needs a CI that excludes meaningful effects.
   Here: rCGC count ~ order + log Mb + (log Mb)^2 + log2(1 + BGC count), Poisson QMLE,
   SEs clustered three ways; and the reverse model for BGCs. The coefficient is the RR
   per doubling of (1 + the other cluster count) at equal size within order.
"""
import math
import os
import sys
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DER = os.environ.get("USAL_DERIVED") or os.path.join(REPO, "derived", "run2")
P = lambda n: os.path.join(DER, n)
REF = "Rhizobiales"
NBOOT = int(os.environ.get("AUDIT_NBOOT", "1999"))
rng = np.random.default_rng(20261211)
warnings.filterwarnings("ignore")


def ex(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float("inf")


# ------------------------------------------------------------------ population, as section 2
d = pd.read_csv(P("rcgc_counts_full.csv"))
d = d[d.n_rcgc.notna()].copy()
d["n_rcgc"] = d.n_rcgc.astype(int)
d["mb"] = d.size_bp / 1e6
big = d[d.size_bp >= 50e3].groupby("order").filter(lambda g: len(g) >= 40).copy()
big["log_mb"] = np.log(big.mb)
big["cl_ptu"] = big.ptu_rs.where(big.ptu_rs.notna(), "solo:" + big.accession)
big["cl_species"] = big.species
mob = pd.read_csv(P("mobsuite_typing.csv"), usecols=["accession", "primary_cluster_id"])
big = big.merge(mob, on="accession", how="left")
big["cl_mob"] = big.primary_cluster_id.where(big.primary_cluster_id.notna(), "solo:" + big.accession)
SCHEMES = {"ptu": "cl_ptu", "species": "cl_species", "mob": "cl_mob"}
zero_r = sorted(o for o, s in big.groupby("order") if s.n_rcgc.sum() == 0)
zero_b = sorted(o for o, s in big.groupby("order") if s.n_bgc.sum() == 0)


def glm(y, X, groups=None):
    m = sm.GLM(y, X, family=sm.families.Poisson())
    if groups is None:
        return m.fit(maxiter=100)
    return m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})


# model A design
A = big[~big.order.isin(zero_r)].reset_index(drop=True)
XA = pd.get_dummies(A.order, dtype=float).drop(columns=[REF])
XA["log_mb"] = A.log_mb
XA = sm.add_constant(XA)
yA = A.n_rcgc.values.astype(float)
ordersA = [c for c in XA.columns if c not in ("const", "log_mb")]

# model B design (stacked)
B0 = big[~big.order.isin(zero_r + zero_b)].reset_index(drop=True)
L = pd.concat([B0.assign(count=B0.n_rcgc, is_rcgc=1.0),
               B0.assign(count=B0.n_bgc, is_rcgc=0.0)], ignore_index=True)
ordersB = sorted(o for o in L.order.unique() if o != REF)
XB = pd.DataFrame({"const": 1.0, "is_rcgc": L.is_rcgc, "log_mb": L.log_mb,
                   "rcgc_x_log_mb": L.is_rcgc * L.log_mb})
for o in ordersB:
    dm = (L.order == o).astype(float)
    XB["o:" + o] = dm
    XB["ratio:" + o] = dm * L.is_rcgc
yB = L["count"].values.astype(float)

# --- 0. the point estimates must equal the published table ---------------------------------
pub = pd.read_csv(P("order_models_clustered.csv"))
fA = glm(yA, XA, A.cl_ptu.values)
fB = glm(yB, XB, L.cl_ptu.values)
dev = []
for _, r in pub.iterrows():
    if r.model == "A_rcgc_rate":
        dev.append(abs(ex(fA.params[r.order]) - r.rr) / r.rr)
    elif r.model == "B_rcgc_bgc_balance":
        dev.append(abs(ex(fB.params["ratio:" + r.order]) - r.rr) / r.rr)
print("=== 0. reproduction of derived order_models_clustered.csv ===")
print("   %d terms refit; largest relative difference in RR: %.1e  (%s)"
      % (len(dev), max(dev), "OK" if max(dev) < 1e-4 else "MISMATCH"))

# --- 1. multiple testing ----------------------------------------------------------------------
print("\n=== 1. multiple testing: Holm (FWER) and BH (FDR) on p_max over clustering schemes ===")


def adjust(frame, label, pcol="p_max"):
    f = frame.copy()
    f["holm"] = multipletests(f[pcol], method="holm")[1]
    f["bh"] = multipletests(f[pcol], method="fdr_bh")[1]
    print("\n   %s (%d tests)" % (label, len(f)))
    print("   %-38s %7s %10s %10s %10s  %s" % ("term", "RR/OR", "p_max", "Holm", "BH", "verdict"))
    for _, r in f.sort_values(pcol).iterrows():
        if r[pcol] >= 0.05:
            continue
        v = ("survives both" if r.holm < 0.05 else
             "FDR only" if r.bh < 0.05 else "LOST under correction")
        print("   %-38s %7.2f %10.2g %10.2g %10.2g  %s" % (r.term[:38], r.est, r[pcol], r.holm, r.bh, v))
    ns = (f[pcol] >= 0.05).sum()
    print("   (+ %d terms with p_max >= 0.05 before correction)" % ns)
    f["family"] = label
    return f


pub["p_max"] = pub[["p_ptu", "p_species", "p_mob"]].max(axis=1)
pub["est"] = pub.rr
pub["term"] = pub.order
fams = []
fams.append(adjust(pub[pub.model == "A_rcgc_rate"], "A rCGC rate by order (vs Rhizobiales)"))
fams.append(adjust(pub[pub.model == "B_rcgc_bgc_balance"], "B rCGC:BGC balance by order"))
fams.append(adjust(pub[pub.model == "B_contrast"], "B pole contrasts"))
mm = pd.read_csv(P("mobility_models.csv"))
mm = mm[mm.model.isin(["A rCGC", "B BGC", "C balance"])].copy()
mm["p_max"] = mm[["p_ptu", "p_species", "p_mob"]].max(axis=1)
mm["est"], mm["term"] = mm.rr, mm.model + " " + mm.term
fams.append(adjust(mm, "Q5 mobility models A-C"))
bs = pd.read_csv(P("bigscape_stats.csv"))
bs = bs[(bs.section == "S2b") & bs.item.str.endswith("base")].copy()
bs["est"], bs["term"] = bs["or"], bs["item"]
fams.append(adjust(bs, "Q6 BiG-SCAPE spread, rCGC vs BGC (all cutoffs)"))

# --- 2. few-cluster bootstrap ------------------------------------------------------------------
print("\n=== 2. species-level pairs bootstrap, stratified by order (%d refits) ===" % NBOOT)
print("   percentile 95%% CI of the RR; 'sep' = share of resamples where the order had zero")
print("   rCGCs (A) or zero of one cluster type (B), i.e. the ratio is 0 or infinite.")


def species_index(frame):
    idx = {}
    for (o, sp), g in frame.groupby(["order", "cl_species"]).groups.items():
        idx.setdefault(o, []).append(np.asarray(g))
    return idx


def draw(idx):
    parts = []
    for o, lst in idx.items():
        pick = rng.integers(0, len(lst), len(lst))
        parts.extend(lst[i] for i in pick)
    return np.concatenate(parts)


def boot(X, y, terms, idx, count_check):
    Xv = X.values
    out = np.full((NBOOT, len(terms)), np.nan)
    cols = list(X.columns)
    ti = [cols.index(t) for t in terms]
    for b in range(NBOOT):
        ii = draw(idx)
        sep = count_check(ii)
        try:
            res = sm.GLM(y[ii], Xv[ii], family=sm.families.Poisson()).fit(maxiter=50)
            par = res.params
        except Exception:
            continue
        for j, t in enumerate(terms):
            out[b, j] = sep.get(t, par[ti[j]])
    return out


def ci(v):
    v = v[~np.isnan(v)]
    lo, hi = np.quantile(v, [0.025, 0.975], method="inverted_cdf")
    return ex(lo), ex(hi)


idxA = species_index(A)
ordA = A.order.values
rA = A.n_rcgc.values


def checkA(ii):
    s = pd.Series(rA[ii]).groupby(ordA[ii]).sum()
    return {o: -np.inf for o in ordersA if s.get(o, 0) == 0}


bA = boot(XA, yA, ordersA, idxA, checkA)
rowsA = []
for j, o in enumerate(ordersA):
    lo, hi = ci(bA[:, j])
    sep = np.mean(np.isinf(bA[:, j]))
    r = pub[(pub.model == "A_rcgc_rate") & (pub.order == o)].iloc[0]
    rowsA.append((o, r.rr, r.p_max, lo, hi, sep, A[A.order == o].cl_species.nunique()))
print("\n   A. rCGC rate vs %s at equal size" % REF)
print("   %-18s %4s %6s %9s  %-15s %5s  %s" % ("order", "spp", "RR", "p_max", "boot 95% CI", "sep", ""))
for o, rr, p, lo, hi, sep, nsp in sorted(rowsA, key=lambda x: x[1]):
    sig_s = p < 0.05
    sig_b = lo > 1 or hi < 1
    flag = ("agree, significant" if sig_s and sig_b else "agree, n.s." if not sig_s and not sig_b
            else "BOOTSTRAP DOES NOT CONFIRM" if sig_s else "bootstrap only")
    print("   %-18s %4d %6.2f %9.2g  %5.2f-%-9.2f %4.0f%%  %s" % (o[:18], nsp, rr, p, lo, hi, 100 * sep, flag))

idxB = species_index(L.iloc[:len(B0)])        # resample plasmids, take both rows
nB = len(B0)
ordB = B0.order.values
rB, gB = B0.n_rcgc.values, B0.n_bgc.values


def bootB(terms_vec):
    """terms_vec: dict name -> coefficient vector (contrast) over XB columns"""
    Xv = XB.values
    cols = list(XB.columns)
    out = {k: np.full(NBOOT, np.nan) for k in terms_vec}
    for b in range(NBOOT):
        ii = draw(idxB)
        sr = pd.Series(rB[ii]).groupby(ordB[ii]).sum()
        sg = pd.Series(gB[ii]).groupby(ordB[ii]).sum()
        jj = np.concatenate([ii, ii + nB])
        try:
            par = sm.GLM(yB[jj], Xv[jj], family=sm.families.Poisson()).fit(maxiter=50).params
        except Exception:
            continue
        for k, (vec, involved) in terms_vec.items():
            val = float(vec @ par)
            for o, sign in involved:
                if sr.get(o, 0) == 0:
                    val = -np.inf * sign
                elif sg.get(o, 0) == 0:
                    val = np.inf * sign
            out[k][b] = val
    return out


cols = list(XB.columns)
tv = {}
for o in ordersB:
    v = np.zeros(len(cols)); v[cols.index("ratio:" + o)] = 1
    tv[o] = (v, [(o, 1)])
for a, b_ in [("Pseudomonadales", "Bacillales"), ("Pseudomonadales", "Streptomycetales"),
              ("Pseudomonadales", "Enterobacterales")]:
    v = np.zeros(len(cols)); v[cols.index("ratio:" + a)] += 1; v[cols.index("ratio:" + b_)] -= 1
    tv["%s vs %s" % (a, b_)] = (v, [(a, 1), (b_, -1)])
bB = bootB(tv)
print("\n   B. rCGC:BGC balance (ratio-of-ratios) vs %s, and the poles head to head" % REF)
print("   %-36s %6s %9s  %-15s %5s  %s" % ("term", "RoR", "p_max", "boot 95% CI", "sep", ""))
for k in tv:
    if " vs " in k:
        r = pub[(pub.model == "B_contrast") & (pub.order == k)].iloc[0]
    else:
        r = pub[(pub.model == "B_rcgc_bgc_balance") & (pub.order == k)].iloc[0]
    lo, hi = ci(bB[k])
    sep = np.mean(np.isinf(bB[k]))
    sig_s, sig_b = r.p_max < 0.05, (lo > 1 or hi < 1)
    flag = ("agree, significant" if sig_s and sig_b else "agree, n.s." if not sig_s and not sig_b
            else "BOOTSTRAP DOES NOT CONFIRM" if sig_s else "bootstrap only")
    print("   %-36s %6.2f %9.2g  %5.2f-%-9.2f %4.0f%%  %s" % (k[:36], r.rr, r.p_max, lo, hi, 100 * sep, flag))

# --- 3. Q1 as an estimate with a CI --------------------------------------------------------------
print("\n=== 3. Q1 independence, estimated: does one cluster type predict the other at equal size? ===")
print("   Poisson QMLE, order FE + log Mb + (log Mb)^2; RR per doubling of (1 + other count)")
for lab, y, other, drop in [("rCGC ~ BGC", "n_rcgc", "n_bgc", zero_r),
                            ("BGC ~ rCGC", "n_bgc", "n_rcgc", zero_b)]:
    Q = big[~big.order.isin(drop)].reset_index(drop=True)
    X = pd.get_dummies(Q.order, dtype=float).drop(columns=[REF])
    X["log_mb"], X["log_mb2"] = Q.log_mb, Q.log_mb ** 2
    X["l2_other"] = np.log2(1 + Q[other])
    X = sm.add_constant(X)
    yy = Q[y].values.astype(float)
    line = []
    for k, col in SCHEMES.items():
        f = glm(yy, X, Q[col].values)
        lo, hi = f.conf_int().loc["l2_other"].values
        line.append("%s %.2f (%.2f-%.2f) p %.2g" % (k, ex(f.params["l2_other"]), ex(lo), ex(hi),
                                                   f.pvalues["l2_other"]))
    print("   %-11s n=%d | %s" % (lab, len(Q), " | ".join(line)))
    # same, any vs none
    X2 = X.drop(columns="l2_other").assign(any_other=(Q[other] > 0).astype(float))
    fs = {k: glm(yy, X2, Q[c].values) for k, c in SCHEMES.items()}
    lo, hi = fs["species"].conf_int().loc["any_other"].values
    ps = [fs[k].pvalues["any_other"] for k in SCHEMES]
    print("   %-11s carries >= 1 of the other type: RR %.2f (%.2f-%.2f, species) p PTU/species/MOB %s -> %s"
          % ("", ex(fs["species"].params["any_other"]), ex(lo), ex(hi),
             " / ".join("%.2g" % p for p in ps), "robust" if max(ps) < 0.05 else "NOT robust"))

# Finer controls (added after the first pass showed rCGC ~ BGC is not null): genus fixed
# effects instead of order, size as deciles of log Mb; and the symmetric version, a
# presence/absence logit, whose odds ratio is the same whichever way round it is asked.
print("\n   with genus FE and size deciles (genera where the outcome occurs); p under PTU / species / MOB:")
for lab, y, other in [("rCGC ~ BGC", "n_rcgc", "n_bgc"), ("BGC ~ rCGC", "n_bgc", "n_rcgc")]:
    Q = big[big.groupby("genus")[y].transform("sum") > 0].reset_index(drop=True)
    X = pd.get_dummies(Q.genus.astype(str), prefix="g", dtype=float).iloc[:, 1:]
    X = pd.concat([X, pd.get_dummies(pd.qcut(Q.log_mb, 10, labels=False), prefix="sz",
                                     dtype=float).iloc[:, 1:]], axis=1)
    X["any_other"] = (Q[other] > 0).astype(float)
    fs = {k: glm(Q[y].values.astype(float), sm.add_constant(X), Q[c].values) for k, c in SCHEMES.items()}
    lo, hi = fs["species"].conf_int().loc["any_other"].values
    ps = [fs[k].pvalues["any_other"] for k in SCHEMES]
    print("   %-11s n=%d  carries >= 1 of the other type: RR %.2f (%.2f-%.2f, species) p %s -> %s"
          % (lab, len(Q), ex(fs["species"].params["any_other"]), ex(lo), ex(hi),
             " / ".join("%.2g" % p for p in ps), "robust" if max(ps) < 0.05 else "NOT robust"))
Q = big[(big.groupby("genus").n_rcgc.transform("sum") > 0)
        & (big.groupby("genus").n_bgc.transform("sum") > 0)].reset_index(drop=True)
X = pd.get_dummies(Q.genus.astype(str), prefix="g", dtype=float).iloc[:, 1:]
X = pd.concat([X, pd.get_dummies(pd.qcut(Q.log_mb, 10, labels=False), prefix="sz",
                                 dtype=float).iloc[:, 1:]], axis=1)
X["any_bgc"] = (Q.n_bgc > 0).astype(float)
yy = (Q.n_rcgc > 0).astype(float).values
for k, col in SCHEMES.items():
    f = sm.GLM(yy, sm.add_constant(X), family=sm.families.Binomial()).fit(
        cov_type="cluster", cov_kwds={"groups": pd.factorize(Q[col])[0]})
    lo, hi = f.conf_int().loc["any_bgc"].values
    print("   presence logit, any rCGC ~ any BGC + genus + size deciles (n=%d), %-7s: OR %.2f (%.2f-%.2f) p %.2g"
          % (len(Q), k, ex(f.params["any_bgc"]), ex(lo), ex(hi), f.pvalues["any_bgc"]))
