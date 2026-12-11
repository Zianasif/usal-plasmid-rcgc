#!/usr/bin/env python3
"""Q5: do rCGCs sit on plasmids that can move?  (MOB-suite mobility class, stage 4)

The part of the founding thesis that this dataset CAN test (FINDINGS section 5 showed the
host-range version cannot be). MOB-suite gives a mobility class for every plasmid, not
just the 39% with a PTU, and a lineage label (MOB cluster) for nearly all of them.

Same rules as order_models_clustered.py:
* plasmids >= 50 kb (below that rCGCs barely occur: FINDINGS section 3), orders n >= 40,
  orders with zero rCGCs dropped (they are separated in a Poisson fit);
* Poisson quasi-likelihood, log(Mb) a FREE covariate, order fixed effects, so every rate
  ratio is "at equal plasmid size, within order";
* SEs clustered on lineage three ways: PTU, host species, MOB primary cluster. A claim
  counts only if it survives all three.

Models (reference class: non-mobilizable):
  A  rCGC ~ mobility + order + log(Mb)
  B  BGC  ~ mobility + order + log(Mb)          the negative control
  C  stacked rCGC + BGC rows: does mobility shift the BALANCE? (type x mobility). A
     mobility effect on rCGCs that BGCs share is a property of the plasmids, not of
     catabolic clusters.
Sensitivity: A refit without plasmids > 1 Mb (chromids/megaplasmids: large, rarely
mobile, catabolism-rich), with size bands instead of log(Mb), and within the orders that
hold most rCGCs.

Reads derived/rcgc_counts_full.csv and derived/mobsuite_typing.csv (USAL_DERIVED picks
the run). Writes derived/mobility_models.csv.
"""
import math

import numpy as np
import pandas as pd
import statsmodels.api as sm

from usal_paths import derived

CLASSES = ["conjugative", "mobilizable"]          # vs non-mobilizable
d = pd.read_csv(derived("rcgc_counts_full.csv"))
m = pd.read_csv(derived("mobsuite_typing.csv"))
d = d.merge(m[["accession", "predicted_mobility", "primary_cluster_id"]], on="accession",
            how="left")
d = d[d.n_rcgc.notna() & d.predicted_mobility.notna()].copy()
d["n_rcgc"] = d.n_rcgc.astype(int)
d["mb"] = d.size_bp / 1e6
d["log_mb"] = np.log(d.mb)
d["cl_ptu"] = d.ptu_rs.where(d.ptu_rs.notna(), "solo:" + d.accession)
d["cl_species"] = d.species
d["cl_mob"] = d.primary_cluster_id.where(d.primary_cluster_id.notna(), "solo:" + d.accession)
SCHEMES = {"ptu": "cl_ptu", "species": "cl_species", "mob": "cl_mob"}


def ex(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float("inf")


def fit(y, X, groups=None):
    mdl = sm.GLM(y, X, family=sm.families.Poisson())
    if groups is None:
        return mdl.fit()
    return mdl.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})


def population(frame):
    big = frame[frame.size_bp >= 50e3]
    big = big.groupby("order").filter(lambda g: len(g) >= 40)
    zero = sorted(o for o, s in big.groupby("order") if s.n_rcgc.sum() == 0)
    return big[~big.order.isin(zero)].copy(), zero


def design(frame, size="linear", with_order=True):
    X = pd.DataFrame({"const": 1.0}, index=frame.index)
    for c in CLASSES:
        if (frame.predicted_mobility == c).any():      # an empty class would be singular
            X[c] = (frame.predicted_mobility == c).astype(float)
    if size == "linear":
        X["log_mb"] = frame.log_mb
    else:
        band = pd.cut(frame.size_bp, [50e3, 100e3, 200e3, 500e3, 1e6, 1e12], right=False)
        dm = pd.get_dummies(band.astype(str), dtype=float)
        X = X.join(dm.iloc[:, 1:].add_prefix("band_"))
    if with_order and frame.order.nunique() > 1:
        od = pd.get_dummies(frame.order, dtype=float)
        X = X.join(od.iloc[:, 1:].add_prefix("o_"))
    return X


def report(label, frame, ycol, size="linear", with_order=True, rows=None):
    X = design(frame, size, with_order)
    y = frame[ycol].values.astype(float)
    fits = {"naive": fit(y, X)}
    for k, col in SCHEMES.items():
        fits[k] = fit(y, X, frame[col].values)
    for c in [c for c in CLASSES if c in X.columns]:
        r = {"model": label, "term": c, "outcome": ycol, "n": len(frame),
             "n_class": int((frame.predicted_mobility == c).sum()),
             "mob_clusters_class": frame.cl_mob[frame.predicted_mobility == c].nunique(),
             "rr": ex(fits["ptu"].params[c])}
        for k, f in fits.items():
            lo, hi = f.conf_int().loc[c].values
            r["p_" + k], r["lo_" + k], r["hi_" + k] = f.pvalues[c], ex(lo), ex(hi)
        r["p_max_clustered"] = max(r["p_ptu"], r["p_species"], r["p_mob"])
        if rows is not None:
            rows.append(r)
        print("   %-34s %-12s RR %5.2f | p naive %-8.2g PTU %-8.2g spp %-8.2g MOB %-8.2g"
              "| CI(MOB) %.2f-%.2f  [%d, %d MOB clusters]"
              % (label[:34], c, r["rr"], r["p_naive"], r["p_ptu"], r["p_species"],
                 r["p_mob"], r["lo_mob"], r["hi_mob"], r["n_class"], r["mob_clusters_class"]))
    return fits


rows = []
pop, zero = population(d)
print("=== population ===")
print("   plasmids >= 50 kb with a mobility call, orders n >= 40: %d, %d orders"
      % (len(pop), pop.order.nunique()))
print("   orders with zero rCGCs (dropped):", ", ".join(zero) or "-")
print("   clusters: PTU %d, species %d, MOB %d"
      % (pop.cl_ptu.nunique(), pop.cl_species.nunique(), pop.cl_mob.nunique()))

print("\n=== descriptive, by mobility class (>= 50 kb) ===")
print("   %-16s %5s %8s %6s %6s %8s %7s %8s %5s"
      % ("class", "n", "Mb", "rCGC", "BGC", "rCGC/Mb", "BGC/Mb", "%w/rCGC", "MOBcl"))
for c, s in pop.groupby("predicted_mobility"):
    print("   %-16s %5d %8.1f %6d %6d %8.2f %7.2f %7.1f%% %5d"
          % (c, len(s), s.mb.sum(), s.n_rcgc.sum(), s.n_bgc.sum(), s.n_rcgc.sum() / s.mb.sum(),
             s.n_bgc.sum() / s.mb.sum(), 100 * (s.n_rcgc > 0).mean(), s.cl_mob.nunique()))
print("\n   rCGC/Mb by class within size bands:")
bands = [(50e3, 200e3, "50-200 kb"), (200e3, 1e6, "200 kb-1 Mb"), (1e6, 1e12, "> 1 Mb")]
print("   %-12s" % "band" + "".join("%26s" % c for c in ["conjugative", "mobilizable",
                                                         "non-mobilizable"]))
for lo, hi, lab in bands:
    cells = []
    for c in ["conjugative", "mobilizable", "non-mobilizable"]:
        s = pop[(pop.size_bp >= lo) & (pop.size_bp < hi) & (pop.predicted_mobility == c)]
        cells.append("%5.2f/Mb (n=%4d, %3d cl)" % (s.n_rcgc.sum() / s.mb.sum(), len(s),
                                                   s.cl_mob.nunique()) if len(s) else "-")
    print("   %-12s" % lab + "".join("%26s" % x for x in cells))

print("\n=== A. rCGC ~ mobility + order + log(Mb) ===")
report("A rCGC", pop, "n_rcgc", rows=rows)
print("\n=== B. BGC ~ mobility + order + log(Mb)  (negative control) ===")
popB = pop[~pop.order.isin([o for o, s in pop.groupby("order") if s.n_bgc.sum() == 0])]
report("B BGC", popB, "n_bgc", rows=rows)

print("\n=== C. balance: stacked rCGC + BGC, type x mobility ===")
long = pd.concat([popB.assign(count=popB.n_rcgc, is_rcgc=1.0),
                  popB.assign(count=popB.n_bgc, is_rcgc=0.0)], ignore_index=True)
X = pd.DataFrame({"const": 1.0, "is_rcgc": long.is_rcgc, "log_mb": long.log_mb,
                  "rcgc_x_log_mb": long.is_rcgc * long.log_mb})
for o in sorted(long.order.unique())[1:]:
    dm = (long.order == o).astype(float)
    X["o:" + o], X["ox:" + o] = dm, dm * long.is_rcgc
for c in CLASSES:
    dm = (long.predicted_mobility == c).astype(float)
    X[c + "_main"], X["ratio:" + c] = dm, dm * long.is_rcgc
y = long["count"].values.astype(float)
fitsC = {"naive": fit(y, X)}
for k, col in SCHEMES.items():
    fitsC[k] = fit(y, X, long[col].values)
for c in CLASSES:
    t = "ratio:" + c
    r = {"model": "C balance", "term": c, "outcome": "rcgc:bgc", "n": len(popB),
         "rr": ex(fitsC["ptu"].params[t])}
    for k, f in fitsC.items():
        lo, hi = f.conf_int().loc[t].values
        r["p_" + k], r["lo_" + k], r["hi_" + k] = f.pvalues[t], ex(lo), ex(hi)
    r["p_max_clustered"] = max(r["p_ptu"], r["p_species"], r["p_mob"])
    rows.append(r)
    print("   %-12s ratio-of-ratios %5.2f | p PTU %-8.2g spp %-8.2g MOB %-8.2g | CI(MOB) %.2f-%.2f"
          % (c, r["rr"], r["p_ptu"], r["p_species"], r["p_mob"], r["lo_mob"], r["hi_mob"]))
print("   (> 1: the class carries relatively MORE catabolic than biosynthetic clusters)")

print("\n=== D. sensitivity of A ===")
report("A without > 1 Mb", pop[pop.size_bp < 1e6], "n_rcgc", rows=rows)
report("A size bands", pop, "n_rcgc", size="bands", rows=rows)
top = pop.groupby("order").n_rcgc.sum().sort_values(ascending=False).head(4).index
for o in top:
    s = pop[pop.order == o]
    if s.predicted_mobility.isin(CLASSES).sum() < 10:
        print("   within %-24s too few mobile plasmids (%d) to fit"
              % (o, s.predicted_mobility.isin(CLASSES).sum()))
        continue
    report("A within " + o, s, "n_rcgc", with_order=False, rows=rows)

pd.DataFrame(rows).to_csv(derived("mobility_models.csv"), index=False, float_format="%.6g")
print("\nwrote derived/mobility_models.csv (%d rows)" % len(rows))
