"""Substrate profiles of rCGCs across the full 9,180-plasmid run, per order.

Replaces the provisional 265-plasmid Rhizobiales read in FINDINGS section 6.

Unit of counting: the PROTOCLUSTER, i.e. one rhizoSMASH rule hit. A region can hold
several (1,506 regions carry 1,801 rule hits), and two rules in one region are two
catabolic functions, so the rule hit is the natural unit for "what is degraded".
Rule and substrate category are read from the protocluster features of the region GBKs,
which carry /product= (the rule) and /category= (its substrate class).

Lineage check: near-identical plasmids repeat the same rules, so a large PTU can tilt a
profile. Each profile is also computed with every plasmid weighted 1 / (plasmids in its
PTU within the order); unlabelled plasmids weigh 1. Composition differences between
orders are tested at the rule-hit level with a binomial GLM, SEs clustered on PTU and
on species (the two schemes of order_models_clustered.py), never with a naive chi-square.

Writes:
  derived/rcgc_protoclusters.csv          one row per rule hit, all 1,801
  derived/substrate_profiles_by_order.csv  category shares (raw and PTU-weighted) per order
"""
import glob
import os
import re
from collections import Counter

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from usal_paths import RHIZO1 as WORK, derived, rcgc_keep
MIN_HITS = 30          # orders need this many rule hits for a profile
FEAT = re.compile(r"^     (\S+)\s+\S", re.M)


def protoclusters(path):
    """Yield (rule, category, protocluster_number, core_start, core_end) for one region GBK."""
    text = open(path, encoding="utf-8", errors="replace").read()
    feats = text.split("\nORIGIN")[0].split("\nFEATURES", 1)[1]
    marks = [(m.start(), m.group(1)) for m in FEAT.finditer(feats)] + [(len(feats), None)]
    for (s, key), (e, _) in zip(marks, marks[1:]):
        if key != "protocluster":
            continue
        blk = feats[s:e]
        rule = re.findall(r'/product="([^"]+)"', blk)
        cat = re.findall(r'/category="([^"]+)"', blk)
        num = re.findall(r'/protocluster_number="(\d+)"', blk)
        core = re.findall(r'/core_location="\[<?(\d+):>?(\d+)\]"', blk)
        if len(rule) != 1 or len(cat) != 1 or len(num) != 1 or len(core) != 1:
            raise ValueError("unexpected protocluster block in %s" % path)
        yield rule[0], cat[0], int(num[0]), int(core[0][0]), int(core[0][1])


# ---------------------------------------------------------------- harvest rule hits
rows = []
gbks = sorted(glob.glob(os.path.join(WORK, "*", "*.region*.gbk")))
for p in gbks:
    acc = os.path.basename(os.path.dirname(p))
    region = int(re.search(r"\.region(\d+)\.gbk$", p).group(1))
    for rule, cat, num, cs, ce in protoclusters(p):
        rows.append((acc, region, num, rule, cat, cs, ce, ce - cs))
pc = pd.DataFrame(rows, columns=["accession", "region", "protocluster", "rule", "category",
                                 "core_start", "core_end", "core_bp"])
KEEP = rcgc_keep()   # None = every rule hit (the default); else the KOfam-filtered set
n_regions_all = pc.groupby(["accession", "region"]).ngroups
if KEEP is not None:
    pc = pc[[(a, r, u) in KEEP for a, r, u in zip(pc.accession, pc.region, pc.rule)]]
    print("rCGC filter (USAL_RCGC_KEEP): %d rule hits kept" % len(pc))

meta = pd.read_csv(derived("rcgc_counts_full.csv"))
meta = meta[meta.n_rcgc.notna()].copy()
meta["n_rcgc"] = meta.n_rcgc.astype(int)

# integrity: regions per plasmid must equal n_rcgc from the JSON-based count
reg = pc.groupby("accession").region.nunique()
chk = meta.set_index("accession").n_rcgc
mism = (reg.reindex(chk.index, fill_value=0) != chk).sum()
print("=== harvest ===")
print("   region GBKs %d, regions with rule hits %d, rule hits %d, distinct rules %d"
      % (len(gbks), pc.groupby(["accession", "region"]).ngroups, len(pc), pc.rule.nunique()))
print("   plasmids whose region count disagrees with rcgc_counts_full.csv: %d" % mism)
assert mism == 0 and len(gbks) == n_regions_all
assert pc.groupby("rule").category.nunique().max() == 1, "a rule maps to >1 category"
print("   rule hits per region:", dict(sorted(Counter(
    pc.groupby(["accession", "region"]).size()).items())))

pc = pc.merge(meta[["accession", "order", "genus", "species", "size_bp", "ptu_rs"]],
              on="accession", how="left")
pc.to_csv(derived("rcgc_protoclusters.csv"), index=False)
print("   wrote derived/rcgc_protoclusters.csv")

# PTU weight: each plasmid counts 1 / (plasmids of its PTU within its order)
ptu_n = meta.groupby(["order", "ptu_rs"]).size().rename("ptu_n").reset_index()
pc = pc.merge(ptu_n, on=["order", "ptu_rs"], how="left")
pc["w"] = 1.0 / pc.ptu_n.fillna(1.0)
pc["cl_ptu"] = pc.ptu_rs.where(pc.ptu_rs.notna(), "solo:" + pc.accession)

CATS = pc.category.value_counts().index.tolist()

# ---------------------------------------------------------------- whole dataset
print("\n=== whole dataset, %d rule hits ===" % len(pc))
tot = pc.category.value_counts()
wt = pc.groupby("category").w.sum()
print("   %-14s %6s %7s %10s" % ("category", "hits", "share", "PTU-wtd"))
for c in CATS:
    print("   %-14s %6d %6.1f%% %9.1f%%" % (c, tot[c], 100 * tot[c] / tot.sum(),
                                           100 * wt[c] / wt.sum()))
print("   top rules:", ", ".join("%s %d" % kv for kv in pc.rule.value_counts().head(12).items()))

# ---------------------------------------------------------------- per order
hits = pc.order.value_counts()
ORD = [o for o in hits.index if hits[o] >= MIN_HITS]
print("\n=== category shares by order (orders with >= %d rule hits) ===" % MIN_HITS)
print("   raw share, with the PTU-weighted share in brackets where it moves > 5 points")
print("   %-18s %5s %4s %4s " % ("order", "hits", "pl", "spp")
      + "".join("%15s" % c[:13] for c in CATS))
prof = []
for o in ORD:
    s = pc[pc.order == o]
    cells = []
    for c in CATS:
        raw = 100 * (s.category == c).mean()
        wtd = 100 * s.w[s.category == c].sum() / s.w.sum()
        cells.append("%5.1f" % raw + (" (%4.1f)" % wtd if abs(wtd - raw) > 5 else "       "))
        prof.append({"order": o, "category": c, "hits": int((s.category == c).sum()),
                     "order_hits": len(s), "plasmids": s.accession.nunique(),
                     "share": raw / 100, "share_ptu_weighted": wtd / 100})
    print("   %-18s %5d %4d %4d " % (o[:18], len(s), s.accession.nunique(), s.species.nunique())
          + "".join("%15s" % x for x in cells))
P = pd.DataFrame(prof)
P.to_csv(derived("substrate_profiles_by_order.csv"), index=False, float_format="%.4f")
print("   wrote derived/substrate_profiles_by_order.csv")

print("\n   top rules per order:")
for o in ORD:
    s = pc[pc.order == o]
    print("   %-18s %s" % (o[:18], ", ".join("%s %d" % kv for kv in s.rule.value_counts().head(6).items())))

# ---------------------------------------------------------------- tests
print("\n=== does composition differ by order? binomial GLM per category, rule-hit level ===")
print("   joint Wald test over order dummies; also each order vs all others pooled.")
print("   An order with zero hits of a category is perfectly separated (its coefficient runs")
print("   to -inf and the Wald statistic is meaningless), so it is dropped from that")
print("   category's test and listed. Its absence is reported, not tested.")
T = pc[pc.order.isin(ORD)].copy()
print("   %-14s %10s %12s %5s   %s" % ("category", "p (PTU)", "p (species)", "df", "excluded: absent"))
for c in CATS:
    present = T.groupby("order").category.apply(lambda s: (s == c).any())
    absent = sorted(present[~present].index)
    Tc = T[~T.order.isin(absent)]
    # reference level: Rhizobiales, or the largest order present if a filtered run leaves
    # Rhizobiales without this category (the joint Wald test does not depend on it)
    ref = "Rhizobiales" if "Rhizobiales" not in absent else Tc.order.value_counts().index[0]
    X = sm.add_constant(pd.get_dummies(Tc.order, dtype=float).drop(columns=[ref]))
    idx = list(range(1, X.shape[1]))
    y = (Tc.category == c).astype(float).values
    ps = []
    for g in ["cl_ptu", "species"]:
        f = sm.GLM(y, X, family=sm.families.Binomial()).fit(
            cov_type="cluster", cov_kwds={"groups": pd.factorize(Tc[g])[0]})
        b = f.params.values[idx]
        V = f.cov_params().values[np.ix_(idx, idx)]
        w = float(b @ np.linalg.pinv(V) @ b)
        ps.append(stats.chi2.sf(w, len(idx)))
    print("   %-14s %10.2g %12.2g %5d   %s" % (c, ps[0], ps[1], len(idx), ", ".join(absent) or "-"))

print("\n   order vs the rest, per category: odds ratio, and the LARGER of the two p-values")
print("   (only cells with max p < 0.01 shown)")
for o in ORD:
    out = []
    xo = sm.add_constant((T.order == o).astype(float).values)
    for c in CATS:
        y = (T.category == c).astype(float).values
        if y[T.order == o].sum() == 0:
            out.append("%s absent" % c)
            continue
        pv, orr = [], None
        for g in ["cl_ptu", "species"]:
            f = sm.GLM(y, xo, family=sm.families.Binomial()).fit(
                cov_type="cluster", cov_kwds={"groups": pd.factorize(T[g])[0]})
            pv.append(f.pvalues[1])
            orr = np.exp(f.params[1])
        if max(pv) < 0.01:
            out.append("%s OR %.2f (p<=%.1g)" % (c, orr, max(pv)))
    print("   %-18s %s" % (o[:18], "; ".join(out) if out else "-"))

# ---------------------------------------------------------------- Rhizobiales, for section 6
R = pc[pc.order == "Rhizobiales"]
print("\n=== Rhizobiales, full set: %d rule hits in %d regions on %d plasmids ==="
      % (len(R), R.groupby(["accession", "region"]).ngroups, R.accession.nunique()))
print("   top rules:", ", ".join("%s %d" % kv for kv in R.rule.value_counts().head(10).items()))
print("   regions by host genus:", ", ".join(
    "%s %d" % kv for kv in R.drop_duplicates(["accession", "region"]).genus.value_counts().head(6).items()))
big_ptu = R.groupby("ptu_rs").size().sort_values(ascending=False).head(3)
print("   largest PTUs by rule hits:", ", ".join("%s %d" % kv for kv in big_ptu.items()),
      "| PTU-labelled share of hits: %.0f%%" % (100 * R.ptu_rs.notna().mean()))
