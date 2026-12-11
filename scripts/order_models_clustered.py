"""Refit the order models with standard errors that respect lineage pseudo-replication.

Replaces the order model in analyse.py (sections 4 and A), whose NB fit hit alpha = 0 and
whose SEs treated every plasmid as independent. FINDINGS section 5 shows what that does:
a host-range effect at p = 3.7e-05 went to p = 0.105 once SEs were clustered on PTU.

Model choices, and why:

* Poisson quasi-likelihood (GLM) with cluster-robust SEs. The Poisson QMLE is consistent
  for the mean whatever the true variance, and the sandwich covariance absorbs both
  overdispersion and within-lineage correlation. NB maximum likelihood is not robust in
  that way, and the old NB fit collapsed to Poisson anyway (alpha at the boundary).
* log(Mb) as a FREE covariate, not a fixed offset. rCGC density rises super-linearly with
  size (FINDINGS section 4), so a fixed offset under-corrects. Rate ratios are therefore
  "at equal plasmid size". The old offset fit is printed alongside for continuity.
* Two clustering schemes, because PTU labels cover only 39% of plasmids, and unevenly
  across orders (Enterobacterales 78%, Streptomycetales 0%):
    PTU      cluster = PTU where assigned, otherwise the plasmid alone. Precise where
             coverage is good, anti-conservative where it is poor.
    species  cluster = host species. Catches redundant plasmids that have no PTU label
             (repeat sequencing of one strain or species). Coarser, more conservative.
  A claim counts as robust only if it survives both.

Two questions:
  A. Do orders differ in rCGC rate at equal plasmid size?        (rCGC count only)
  B. Do orders differ in the BALANCE of catabolic to biosynthetic clusters?
     This is the section-2 "axis" claim. Fitted as a stacked model, one rCGC row and one
     BGC row per plasmid, count ~ order * type + type * log(Mb), clustered as above. The
     order x type interaction is the log ratio-of-ratios relative to Rhizobiales.

Same population as section 2: plasmids >= 50 kb, orders with n >= 40.
"""
import math
import os
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from usal_paths import derived
REF = "Rhizobiales"

d = pd.read_csv(derived("rcgc_counts_full.csv"))
d = d[d.n_rcgc.notna()].copy()
d["n_rcgc"] = d.n_rcgc.astype(int)
d["mb"] = d.size_bp / 1e6
big = d[d.size_bp >= 50e3].copy()
big = big.groupby("order").filter(lambda g: len(g) >= 40).copy()
big["log_mb"] = np.log(big.mb)
big["cl_ptu"] = big.ptu_rs.where(big.ptu_rs.notna(), "solo:" + big.accession)
big["cl_species"] = big.species
SCHEMES = {"ptu": "cl_ptu", "species": "cl_species"}
# third lineage label, once MOB-suite has run (stage 4): MOB primary cluster, which covers
# every plasmid. Read from the run's folder; without the file the output is as before.
if os.path.exists(derived("mobsuite_typing.csv")):
    _mob = pd.read_csv(derived("mobsuite_typing.csv"), usecols=["accession", "primary_cluster_id"])
    big = big.merge(_mob, on="accession", how="left")
    big["cl_mob"] = big.primary_cluster_id.where(big.primary_cluster_id.notna(),
                                                 "solo:" + big.accession)
    SCHEMES["mob"] = "cl_mob"


def ex(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float("inf")


def design(data, col, ref, extra):
    X = pd.get_dummies(data[col].astype(str), dtype=float).drop(columns=[ref])
    for name, vals in extra.items():
        X[name] = vals
    return sm.add_constant(X)


def fit(y, X, groups=None):
    m = sm.GLM(y, X, family=sm.families.Poisson())
    if groups is None:
        return m.fit()
    return m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})


def wald_joint(res, idx):
    """Joint Wald chi2 test that the coefficients at idx are all zero."""
    b = res.params.values[idx]
    V = res.cov_params().values[np.ix_(idx, idx)]
    w = float(b @ np.linalg.pinv(V) @ b)
    return w, len(idx), stats.chi2.sf(w, len(idx))


# ----------------------------------------------------------------------------------
print("=== population ===")
print("   plasmids >= 50 kb in orders with n >= 40: %d, %d orders" % (len(big), big.order.nunique()))
print("   PTU-labelled: %d (%.0f%%)" % (big.ptu_rs.notna().sum(), 100 * big.ptu_rs.notna().mean()))
print("   clusters: PTU scheme %d, species scheme %d"
      % (big.cl_ptu.nunique(), big.cl_species.nunique()))

zero_r = sorted(o for o, s in big.groupby("order") if s.n_rcgc.sum() == 0)
zero_b = sorted(o for o, s in big.groupby("order") if s.n_bgc.sum() == 0)
print("   orders with zero rCGCs (separated, excluded from A and B):", ", ".join(zero_r))
print("   orders with zero BGCs  (excluded from B):", ", ".join(zero_b) or "-")

# ----------------------------------------------------------------------------------
print("\n=== A. rCGC ~ order + log(Mb), Poisson QMLE ===")
A = big[~big.order.isin(zero_r)].copy()
XA = design(A, "order", REF, {"log_mb": A.log_mb.values})
yA = A.n_rcgc.values.astype(float)
fits = {"naive": fit(yA, XA)}
for k, col in SCHEMES.items():
    fits[k] = fit(yA, XA, A[col].values)

# the old specification, for continuity with FINDINGS section 2
XO = design(A, "order", REF, {})
old = sm.NegativeBinomial(yA, XO.values, offset=np.log(A.mb.values)).fit(disp=0, maxiter=300)
print("   old spec (NB, log-Mb offset, naive SEs): alpha = %.3g" % old.params[-1])

b_size = fits["ptu"].params["log_mb"]
print("   size elasticity (coef on log Mb) = %.2f, PTU-clustered CI %.2f-%.2f"
      % (b_size, *fits["ptu"].conf_int().loc["log_mb"].values))
print("   (1.0 = proportional to size; > 1 = super-linear, which is why the offset is wrong)")

rowsA = []
for o in [c for c in XA.columns if c not in ("const", "log_mb")]:
    s = A[A.order == o]
    r = {"model": "A_rcgc_rate", "order": o, "n": len(s),
         "n_ptu_clusters": s.cl_ptu.nunique(), "n_species": s.cl_species.nunique(),
         "ptu_coverage": round(s.ptu_rs.notna().mean(), 3),
         "rr": ex(fits["ptu"].params[o]),
         "rr_old_offset_nb": ex(old.params[list(XO.columns).index(o)]),
         "p_old_offset_nb": old.pvalues[list(XO.columns).index(o)]}
    for k, f in fits.items():
        lo, hi = f.conf_int().loc[o].values
        r["p_" + k], r["lo_" + k], r["hi_" + k] = f.pvalues[o], ex(lo), ex(hi)
    rowsA.append(r)
TA = pd.DataFrame(rowsA).sort_values("rr")

print("\n   rate ratio vs %s at equal size; p-values under three SE schemes" % REF)
print("   %-18s %5s %4s %4s %6s | %9s %9s %9s | %-13s %-13s"
      % ("order", "n", "PTUs", "spp", "RR", "p naive", "p PTU", "p species",
         "CI PTU", "CI species"))
for _, r in TA.iterrows():
    print("   %-18s %5d %4d %4d %6.2f | %9.2g %9.2g %9.2g | %5.2f-%-7.2f %5.2f-%-7.2f"
          % (r.order[:18], r.n, r.n_ptu_clusters, r.n_species, r.rr,
             r.p_naive, r.p_ptu, r.p_species, r.lo_ptu, r.hi_ptu, r.lo_species, r.hi_species))
idx = [i for i, c in enumerate(XA.columns) if c not in ("const", "log_mb")]
for k in fits:
    w, df_, p = wald_joint(fits[k], idx)
    print("   joint test, any order differs (%-7s): chi2 = %7.1f on %d df, p = %.2g" % (k, w, df_, p))

# ----------------------------------------------------------------------------------
print("\n=== B. catabolic/biosynthetic balance: stacked rCGC + BGC model ===")
B0 = big[~big.order.isin(zero_r + zero_b)].copy()
long = pd.concat([
    B0.assign(count=B0.n_rcgc, is_rcgc=1.0),
    B0.assign(count=B0.n_bgc, is_rcgc=0.0)], ignore_index=True)
orders = sorted(o for o in long.order.unique() if o != REF)
XB = pd.DataFrame({"const": 1.0, "is_rcgc": long.is_rcgc,
                   "log_mb": long.log_mb, "rcgc_x_log_mb": long.is_rcgc * long.log_mb})
for o in orders:
    dm = (long.order == o).astype(float)
    XB["o:" + o] = dm
    XB["ratio:" + o] = dm * long.is_rcgc
yB = long["count"].values.astype(float)
fitsB = {"naive": fit(yB, XB)}
for k, col in SCHEMES.items():
    fitsB[k] = fit(yB, XB, long[col].values)   # both rows of a plasmid share its cluster

rowsB = []
for o in orders:
    s = B0[B0.order == o]
    c = "ratio:" + o
    r = {"model": "B_rcgc_bgc_balance", "order": o, "n": len(s),
         "n_ptu_clusters": s.cl_ptu.nunique(), "n_species": s.cl_species.nunique(),
         "ptu_coverage": round(s.ptu_rs.notna().mean(), 3),
         "rcgc": int(s.n_rcgc.sum()), "bgc": int(s.n_bgc.sum()),
         "raw_ratio": (s.n_rcgc.sum() / s.n_bgc.sum()),
         "rr": ex(fitsB["ptu"].params[c])}
    for k, f in fitsB.items():
        lo, hi = f.conf_int().loc[c].values
        r["p_" + k], r["lo_" + k], r["hi_" + k] = f.pvalues[c], ex(lo), ex(hi)
    rowsB.append(r)
ref = B0[B0.order == REF]
TB = pd.DataFrame(rowsB).sort_values("rr", ascending=False)

print("   ratio-of-ratios: (rCGC:BGC in order) / (rCGC:BGC in %s), at equal size" % REF)
print("   %s raw rCGC:BGC = %d:%d = %.2f" % (REF, ref.n_rcgc.sum(), ref.n_bgc.sum(),
                                           ref.n_rcgc.sum() / ref.n_bgc.sum()))
print("   %-18s %5s %5s %4s %6s %7s | %9s %9s %9s | %-13s %-13s"
      % ("order", "rCGC", "BGC", "spp", "raw", "RoR", "p naive", "p PTU", "p species",
         "CI PTU", "CI species"))
for _, r in TB.iterrows():
    print("   %-18s %5d %5d %4d %6.2f %7.2f | %9.2g %9.2g %9.2g | %5.2f-%-7.2f %5.2f-%-7.2f"
          % (r.order[:18], r.rcgc, r.bgc, r.n_species, r.raw_ratio, r.rr,
             r.p_naive, r.p_ptu, r.p_species, r.lo_ptu, r.hi_ptu, r.lo_species, r.hi_species))
idxB = [i for i, c in enumerate(XB.columns) if c.startswith("ratio:")]
for k in fitsB:
    w, df_, p = wald_joint(fitsB[k], idxB)
    print("   joint test, balance differs across orders (%-7s): chi2 = %7.1f on %d df, p = %.2g"
          % (k, w, df_, p))

print("\n   the poles, head to head (ratio-of-ratios, clustered):")
CONTRASTS = [("Pseudomonadales", "Bacillales"), ("Pseudomonadales", "Streptomycetales"),
             ("Pseudomonadales", "Enterobacterales"), ("Rhizobiales", "Bacillales"),
             ("Rhizobiales", "Streptomycetales")]
rowsC = []
for a, b in CONTRASTS:
    v = np.zeros(len(XB.columns))
    if a != REF:
        v[list(XB.columns).index("ratio:" + a)] += 1
    if b != REF:
        v[list(XB.columns).index("ratio:" + b)] -= 1
    out = {"model": "B_contrast", "order": "%s vs %s" % (a, b)}
    for k, f in fitsB.items():
        t = f.t_test(v)
        est, se = float(np.squeeze(t.effect)), float(np.squeeze(t.sd))
        out["rr"] = ex(est)
        out["p_" + k] = float(np.squeeze(t.pvalue))
        out["lo_" + k], out["hi_" + k] = ex(est - 1.96 * se), ex(est + 1.96 * se)
    rowsC.append(out)
    print("   %-36s RoR %6.1f   p PTU %-9.2g CI %.1f-%-6.1f  p species %-9.2g CI %.1f-%.1f"
          % (out["order"], out["rr"], out["p_ptu"], out["lo_ptu"], out["hi_ptu"],
             out["p_species"], out["lo_species"], out["hi_species"]))

# ----------------------------------------------------------------------------------
print("\n=== C. does any of this depend on how size enters the model? ===")
print("   refit A and B with log(Mb) + log(Mb)^2, and with size-band dummies instead")
print("   (bands 50-100k, 100-200k, 200-500k, 500k-1M, >1M; type-specific in B).")
print("   cell = RR, then the LARGER of the PTU and species p-values (robust only if both hold)")
EDGES = [50e3, 100e3, 200e3, 500e3, 1e6, 1e12]


def size_terms(frame, spec):
    if spec == "linear":
        return {"s_l": frame.log_mb.values}
    if spec == "quadratic":
        return {"s_l": frame.log_mb.values, "s_l2": frame.log_mb.values ** 2}
    band = pd.cut(frame.size_bp, EDGES, right=False).astype(str)
    dm = pd.get_dummies(band, dtype=float)
    dm = dm.drop(columns=sorted(dm.columns, key=lambda c: float(c.split(",")[0][1:]))[0])
    return {"s_" + c: dm[c].values for c in dm.columns}


def refit_A(spec):
    X = design(A, "order", REF, size_terms(A, spec))
    return {k: fit(yA, X, A[col].values) for k, col in SCHEMES.items()}


def refit_B(spec):
    X = pd.DataFrame({"const": 1.0, "is_rcgc": long.is_rcgc})
    for nm, vals in size_terms(long, spec).items():
        X[nm] = vals
        X["rcgc_x_" + nm] = vals * long.is_rcgc
    for o in orders:
        dm = (long.order == o).astype(float)
        X["o:" + o] = dm
        X["ratio:" + o] = dm * long.is_rcgc
    return {k: fit(yB, X, long[col].values) for k, col in SCHEMES.items()}


SPECS = ["linear", "quadratic", "bands"]
rowsS = []
for label, refit, prefix, olist in [("A rCGC rate", refit_A, "", list(TA.order)),
                                    ("B balance", refit_B, "ratio:", list(TB.order))]:
    res = {s: refit(s) for s in SPECS}
    print("\n   %s" % label)
    print("   %-18s" % "order" + "".join("%20s" % s for s in SPECS))
    for o in olist:
        cells = []
        for s in SPECS:
            c = prefix + o
            rr = ex(res[s]["ptu"].params[c])
            pmax = max(res[s][k].pvalues[c] for k in SCHEMES)
            cells.append("%6.2f  p<=%-8.2g" % (rr, pmax))
            rowsS.append({"model": label, "order": o, "size_spec": s, "rr": rr,
                          **{"p_" + k: res[s][k].pvalues[c] for k in SCHEMES}})
        print("   %-18s" % o[:18] + "".join("%20s" % c for c in cells))
pd.DataFrame(rowsS).to_csv(derived("order_models_size_sensitivity.csv"),
                           index=False, float_format="%.6g")
print("\nwrote derived/order_models_size_sensitivity.csv")

# ----------------------------------------------------------------------------------
print("\n=== D. is the Pseudomonadales pole just the classic degradative plasmids? ===")
print("   11 Pseudomonadales plasmids carry a Naphthalene rule hit: NAH7, pWW0, pDTG1,")
print("   pND6-1, pNAH20, pWW53, pDK1 and kin - isolated and sequenced BECAUSE they degrade")
print("   aromatics, so the collection over-represents them. Refit B without them.")
naph = set(B0.accession[(B0.order == "Pseudomonadales")
                        & B0.rcgc_rules.fillna("").str.contains(r"\bNaphthalene\b")])
putida = set(B0.accession[B0.species == "Pseudomonas putida"])
for lab, drop in [("all", set()), ("minus naphthalene plasmids", naph),
                  ("minus all P. putida", putida)]:
    keep_ = ~long.accession.isin(drop)
    res = {k: fit(yB[keep_.values], XB[keep_.values], long.loc[keep_, col].values)
           for k, col in SCHEMES.items()}
    s = B0[(B0.order == "Pseudomonadales") & ~B0.accession.isin(drop)]
    c = "ratio:Pseudomonadales"
    print("   %-27s n=%3d rCGC:BGC %2d:%d | RoR %.2f  p PTU %-7.2g CI %.2f-%-6.2f p species %-7.2g CI %.2f-%.2f"
          % (lab, len(s), s.n_rcgc.sum(), s.n_bgc.sum(), ex(res["ptu"].params[c]),
             res["ptu"].pvalues[c], *map(ex, res["ptu"].conf_int().loc[c]),
             res["species"].pvalues[c], *map(ex, res["species"].conf_int().loc[c])))

out = pd.concat([TA, TB, pd.DataFrame(rowsC)], ignore_index=True)
if "mob" in SCHEMES:
    print("\n=== E. third clustering: MOB-suite primary cluster (%d clusters) ===" % big.cl_mob.nunique())
    print("   a term is robust only if p < 0.05 under PTU, species AND MOB clustering")
    print("   %-20s %-36s %6s %9s %9s %9s  %s" % ("model", "term", "RR", "p PTU", "p species",
                                                 "p MOB", ""))
    for _, r in out.iterrows():
        two = max(r.p_ptu, r.p_species) < 0.05
        three = two and r.p_mob < 0.05
        if two or r.p_mob < 0.05:
            print("   %-20s %-36s %6.2f %9.2g %9.2g %9.2g  %s"
                  % (r.model[:20], r.order[:36], r.rr, r.p_ptu, r.p_species, r.p_mob,
                     "robust" if three else "LOST under MOB" if two else "MOB only"))
out.to_csv(derived("order_models_clustered.csv"), index=False, float_format="%.6g")
print("\nwrote derived/order_models_clustered.csv (%d rows)" % len(out))
