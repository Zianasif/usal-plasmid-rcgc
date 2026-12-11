"""Q7: exopolysaccharide (EPS) gene clusters on plasmids, epsSMASH. Phase 2.

Reads derived/eps/eps_counts.csv and eps_protoclusters.csv (scripts/eps_collect.py),
derived/run2/rcgc_counts_full.csv + rcgc_protoclusters.csv (rhizoSMASH run 2),
derived/bgc_regions_2023.csv and derived/mobsuite_typing.csv. Writes derived/eps/
eps_models.csv and prints the report.

The project's fixed rules apply (docs/PIPELINE.md section 6, FINDINGS section 4):
* per Mb, and log(size) as a free covariate, never an offset;
* Poisson quasi-likelihood, SEs clustered on PTU, host species and MOB-suite cluster;
  a term is robust only if p < 0.05 under all three;
* and, since the 2026-12-11 audit, a family of tests is Holm-corrected on that max p.
Two tiers are analysed: ALL (epsSMASH's default "loose", every rule) and STRICT (named,
characterised EPS types only). A claim must hold in both.

Sections
  0  totals, tiers, rule and category counts, positive control (S. meliloti pSymB)
  1  size bands: is there a floor, as for rCGCs?
  2  orders (plasmids >= 50 kb, orders n >= 40): EPS/Mb next to rCGC/Mb and BGC/Mb
  3  EPS rate by order vs Rhizobiales, at equal size
  4  is EPS a third axis? EPS vs rCGC and vs BGC at equal size within genus
  5  overlap: do EPS calls sit on the same DNA as rCGC cores or 2023 BGC regions?
  6  mobility: are EPS clusters enriched on conjugative / mobilizable plasmids?
  7  sensitivity: sections 4 and 6 without plasmids > 1 Mb (the megaplasmids)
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
D = lambda *p: os.path.join(REPO, "derived", *p)
REF = "Rhizobiales"
warnings.filterwarnings("ignore")
TIERS = {"all": "n_eps_loose", "strict": "n_eps_strict"}
OUT = []


def ex(x):
    try:
        return math.exp(x)
    except OverflowError:
        return float("inf")


def glm(y, X, groups=None, family=None):
    m = sm.GLM(y, X, family=family or sm.families.Poisson())
    if groups is None:
        return m.fit()
    return m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})


def ci3(fits, term):
    """95% CIs (as rate ratios) under every clustering scheme, for the figures' widest-CI rule."""
    out = {}
    for k, f in fits.items():
        lo, hi = np.exp(f.conf_int().loc[term])
        out["lo_" + k], out["hi_" + k] = lo, hi
    return out


# ------------------------------------------------------------------------------ data
E = pd.read_csv(D("eps", "eps_counts.csv"))
P = pd.read_csv(D("eps", "eps_protoclusters.csv"))
R = pd.read_csv(D("run2", "rcgc_counts_full.csv"), usecols=["accession", "n_rcgc"])
RP = pd.read_csv(D("run2", "rcgc_protoclusters.csv"))
B = pd.read_csv(D("bgc_regions_2023.csv"))
M = pd.read_csv(D("mobsuite_typing.csv"), usecols=["accession", "predicted_mobility", "primary_cluster_id"])
d = E.merge(R, on="accession", how="left").merge(M, on="accession", how="left")
d = d[d.n_eps_loose.notna() & d.n_rcgc.notna()].copy()
for c in ["n_eps_loose", "n_eps_relaxed", "n_eps_strict", "n_rcgc", "n_bgc"]:
    d[c] = d[c].astype(int)
d["log_mb"] = np.log(d.mb)
d["cl_ptu"] = d.ptu_rs.where(d.ptu_rs.notna(), "solo:" + d.accession)
d["cl_species"] = d.species
d["cl_mob"] = d.primary_cluster_id.where(d.primary_cluster_id.notna(), "solo:" + d.accession)
SCHEMES = {"ptu": "cl_ptu", "species": "cl_species", "mob": "cl_mob"}

# ------------------------------------------------------------------------------ 0
print("=== 0. totals ===")
print("   plasmids scored by both epsSMASH and rhizoSMASH run 2: %d, %.1f Mb" % (len(d), d.mb.sum()))
for t in ["loose", "relaxed", "strict"]:
    s = d["n_eps_" + t]
    print("   EPS regions, %-7s tier and stricter: %5d on %4d plasmids (%4.1f%%), %.3f per Mb"
          % (t, s.sum(), (s > 0).sum(), 100 * (s > 0).mean(), s.sum() / d.mb.sum()))
print("   for comparison: rCGC %d (%.3f/Mb) on %d plasmids; BGC %d (%.3f/Mb) on %d"
      % (d.n_rcgc.sum(), d.n_rcgc.sum() / d.mb.sum(), (d.n_rcgc > 0).sum(),
         d.n_bgc.sum(), d.n_bgc.sum() / d.mb.sum(), (d.n_bgc > 0).sum()))
print("\n   rule hits by tier and category:")
print(pd.crosstab(P.category, P.tier, margins=True).to_string().replace("\n", "\n   "))
print("\n   top rules:")
for (rule, t), n in P.groupby(["rule", "tier"]).size().sort_values(ascending=False).head(20).items():
    print("   %-34s %-8s %5d" % (rule, t, n))

print("\n   positive control: S. meliloti plasmids > 1 Mb (pSymA/pSymB-type)")
sm_ = d[(d.species == "Sinorhizobium meliloti") & (d.size_bp > 1e6)]
for acc, name, size in sm_[["accession", "plasmid_name", "size_bp"]].values:
    rules = sorted(set(P[P.accession == acc].rule))
    print("   %-14s %-10s %7.2f Mb  %s" % (acc, name, size / 1e6, ", ".join(rules) or "-"))
smb = sm_[sm_.accession.isin(P[P.rule == "succinoglycan"].accession)]
print("   carrying a succinoglycan call: %d of %d (the exo cluster is on pSymB, not pSymA:"
      " read the list above by replicon type)" % (len(smb), len(sm_)))

# ------------------------------------------------------------------------------ 1
print("\n=== 1. size bands ===")
bands = [(0, 10e3, "<10 kb"), (10e3, 50e3, "10-50 kb"), (50e3, 200e3, "50-200 kb"),
         (200e3, 1e6, "200 kb-1 Mb"), (1e6, 1e12, ">1 Mb")]
print("   %-12s %5s %7s | %6s %7s %7s | %6s %7s | %7s %7s" % (
    "band", "n", "Mb", "EPS", "EPS/Mb", "% w/", "strict", "/Mb", "rCGC/Mb", "BGC/Mb"))
for lo, hi, lab in bands:
    s = d[(d.size_bp >= lo) & (d.size_bp < hi)]
    print("   %-12s %5d %7.1f | %6d %7.2f %6.1f%% | %6d %7.2f | %7.2f %7.2f" % (
        lab, len(s), s.mb.sum(), s.n_eps_loose.sum(), s.n_eps_loose.sum() / s.mb.sum(),
        100 * (s.n_eps_loose > 0).mean(), s.n_eps_strict.sum(), s.n_eps_strict.sum() / s.mb.sum(),
        s.n_rcgc.sum() / s.mb.sum(), s.n_bgc.sum() / s.mb.sum()))
sm_eps = P.merge(d[["accession", "size_bp"]], on="accession")
print("   smallest plasmid with an EPS call: %.1f kb (all tiers), %.1f kb (strict)"
      % (sm_eps.size_bp.min() / 1e3, sm_eps[sm_eps.tier == "strict"].size_bp.min() / 1e3))

# ------------------------------------------------------------------------------ 2
big = d[d.size_bp >= 50e3].groupby("order").filter(lambda g: len(g) >= 40).copy()
print("\n=== 2. orders: plasmids >= 50 kb, orders with n >= 40 (%d plasmids, %d orders) ==="
      % (len(big), big.order.nunique()))
print("   %-18s %5s %6s | %7s %8s %6s | %7s %7s" % ("order", "n", "Mb", "EPS/Mb", "strict/Mb",
                                                    "% w/", "rCGC/Mb", "BGC/Mb"))
g = big.groupby("order").agg(n=("accession", "size"), mb=("mb", "sum"), e=("n_eps_loose", "sum"),
                             es=("n_eps_strict", "sum"), r=("n_rcgc", "sum"), b=("n_bgc", "sum"),
                             w=("n_eps_loose", lambda s: (s > 0).mean()))
g["k"] = g.e / g.mb
for o, r in g.sort_values("k", ascending=False).iterrows():
    print("   %-18s %5d %6.1f | %7.2f %8.2f %5.1f%% | %7.2f %7.2f"
          % (o[:18], r.n, r.mb, r.e / r.mb, r.es / r.mb, 100 * r.w, r.r / r.mb, r.b / r.mb))

# ------------------------------------------------------------------------------ 3
print("\n=== 3. EPS rate by order vs %s at equal size (Poisson QMLE, log Mb free) ===" % REF)
for tier, col in TIERS.items():
    zero = sorted(o for o, s in big.groupby("order") if s[col].sum() == 0)
    A = big[~big.order.isin(zero)].reset_index(drop=True)
    X = pd.get_dummies(A.order, dtype=float).drop(columns=[REF])
    X["log_mb"] = A.log_mb
    X = sm.add_constant(X)
    y = A[col].values.astype(float)
    fits = {k: glm(y, X, A[c].values) for k, c in SCHEMES.items()}
    rows = []
    for o in [c for c in X.columns if c not in ("const", "log_mb")]:
        ps = {k: f.pvalues[o] for k, f in fits.items()}
        lo, hi = np.exp(fits["species"].conf_int().loc[o])
        rows.append({"section": "3 order rate", "tier": tier, "term": o, "est": ex(fits["ptu"].params[o]),
                     **ci3(fits, o), "n": int((A.order == o).sum()),
                     "n_species": A[A.order == o].cl_species.nunique(),
                     "eps": int(A[A.order == o][col].sum()),
                     **{"p_" + k: v for k, v in ps.items()}, "p_max": max(ps.values())})
    T = pd.DataFrame(rows)
    T["holm"] = multipletests(T.p_max, method="holm")[1]
    OUT.append(T)
    print("\n   tier %s; size elasticity %.2f (CI %.2f-%.2f, species); orders with zero EPS, excluded: %s"
          % (tier, fits["species"].params["log_mb"], *fits["species"].conf_int().loc["log_mb"],
             ", ".join(zero) or "-"))
    print("   %-18s %4s %4s %6s %-13s %9s %9s %9s %9s  %s" % ("order", "EPS", "spp", "RR", "CI species",
                                                          "p PTU", "p spp", "p MOB", "Holm", ""))
    for _, r in T.sort_values("est").iterrows():
        v = "robust" if r.holm < 0.05 else ("uncorrected only" if r.p_max < 0.05 else "")
        print("   %-18s %4d %4d %6.2f %5.2f-%-7.2f %9.2g %9.2g %9.2g %9.2g  %s"
              % (r.term[:18], r.eps, r.n_species, r.est, r.lo_species, r.hi_species,
                 r.p_ptu, r.p_species, r.p_mob, r.holm, v))

# ------------------------------------------------------------------------------ 4
print("\n=== 4. a third axis? EPS vs rCGC and vs BGC at equal size within genus ===")
print("   Poisson QMLE, genus FE + size deciles, plasmids >= 50 kb in genera where the outcome")
print("   occurs; RR for carrying >= 1 cluster of the other type. Presence logit is symmetric.")


def cooc(frame, y, other, lab, tier, section="4 co-occurrence"):
    Q = frame[frame.groupby("genus")[y].transform("sum") > 0].reset_index(drop=True)
    X = pd.get_dummies(Q.genus.astype(str), prefix="g", dtype=float).iloc[:, 1:]
    X = pd.concat([X, pd.get_dummies(pd.qcut(Q.log_mb, 10, labels=False), prefix="sz",
                                     dtype=float).iloc[:, 1:]], axis=1)
    X["any_other"] = (Q[other] > 0).astype(float)
    X = sm.add_constant(X)
    fits = {k: glm(Q[y].values.astype(float), X, Q[c].values) for k, c in SCHEMES.items()}
    ps = {k: f.pvalues["any_other"] for k, f in fits.items()}
    lo, hi = np.exp(fits["species"].conf_int().loc["any_other"])
    r = {"section": section, "tier": tier, "term": lab, "est": ex(fits["ptu"].params["any_other"]),
         **ci3(fits, "any_other"), "n": len(Q), **{"p_" + k: v for k, v in ps.items()},
         "p_max": max(ps.values())}
    print("   %-26s %-6s n=%4d  RR %.2f (%.2f-%.2f)  p PTU %-8.2g spp %-8.2g MOB %-8.2g %s"
          % (lab, tier, len(Q), r["est"], lo, hi, ps["ptu"], ps["species"], ps["mob"],
             "p < 0.05 under all 3" if r["p_max"] < 0.05 else ""))
    return r


b50 = d[d.size_bp >= 50e3].copy()
rows = []
for tier, col in TIERS.items():
    rows.append(cooc(b50, col, "n_rcgc", "EPS ~ any rCGC", tier))
    rows.append(cooc(b50, "n_rcgc", col, "rCGC ~ any EPS", tier))
    rows.append(cooc(b50, col, "n_bgc", "EPS ~ any BGC", tier))
    rows.append(cooc(b50, "n_bgc", col, "BGC ~ any EPS", tier))
T4 = pd.DataFrame(rows)
T4["holm"] = multipletests(T4.p_max, method="holm")[1]
OUT.append(T4)
print("   robust after Holm over these %d tests: %s" % (len(T4), ", ".join(
    "%s/%s (Holm %.2g)" % (r.term, r.tier, r.holm) for _, r in T4.iterrows() if r.holm < 0.05) or "none"))

# ------------------------------------------------------------------------------ 5
print("\n=== 5. overlap: is an EPS call the same DNA as an rCGC core or a 2023 BGC region? ===")


def overlaps(a_s, a_e, iv):
    return any(s < a_e and a_s < e for s, e in iv)


rc_iv = RP.groupby("accession").apply(lambda g: list(zip(g.core_start, g.core_end))).to_dict()
rc_rule = RP.groupby("accession").apply(lambda g: list(zip(g.core_start, g.core_end, g.rule))).to_dict()
bg_iv = B.groupby("accession").apply(lambda g: list(zip(g.orig_start, g.orig_end))).to_dict()
Pd = P[P.accession.isin(d.accession)].copy()
Pd["ov_rcgc"] = [overlaps(s, e, rc_iv.get(a, [])) for a, s, e in zip(Pd.accession, Pd.core_start, Pd.core_end)]
Pd["ov_bgc"] = [overlaps(s, e, bg_iv.get(a, [])) for a, s, e in zip(Pd.accession, Pd.core_start, Pd.core_end)]
for tier in ["all", "strict"]:
    s = Pd if tier == "all" else Pd[Pd.tier == "strict"]
    print("   %-6s EPS rule hits %5d: core overlaps an rCGC core %4.1f%%, a 2023 BGC region %4.1f%%"
          % (tier, len(s), 100 * s.ov_rcgc.mean(), 100 * s.ov_bgc.mean()))
hit = []
for a, s, e in Pd.loc[Pd.ov_rcgc, ["accession", "core_start", "core_end"]].values:
    hit += [r for cs, ce, r in rc_rule.get(a, []) if cs < e and s < ce]
print("   rCGC rules overlapped by EPS cores: " + ", ".join(
    "%s %d" % kv for kv in pd.Series(hit).value_counts().head(10).items()))
print("   (BGC regions include their flanks, so the BGC figure is an upper bound)")

# ------------------------------------------------------------------------------ 6
print("\n=== 6. mobility: EPS ~ mobility class + order + log Mb (plasmids >= 50 kb, orders n >= 40) ===")
rows = []
for tier, col in TIERS.items():
    zero = sorted(o for o, s in big.groupby("order") if s[col].sum() == 0)
    A = big[~big.order.isin(zero) & big.predicted_mobility.notna()].reset_index(drop=True)
    for disc in (0, 30):
        mb = A.mb - np.where(A.predicted_mobility == "conjugative", disc / 1e3, 0)
        X = pd.get_dummies(A.order, dtype=float).drop(columns=[REF])
        X["log_mb"] = np.log(mb)
        X["conjugative"] = (A.predicted_mobility == "conjugative").astype(float)
        X["mobilizable"] = (A.predicted_mobility == "mobilizable").astype(float)
        X = sm.add_constant(X)
        fits = {k: glm(A[col].values.astype(float), X, A[c].values) for k, c in SCHEMES.items()}
        for term in ["conjugative", "mobilizable"]:
            ps = {k: f.pvalues[term] for k, f in fits.items()}
            lo, hi = np.exp(fits["species"].conf_int().loc[term])
            r = {"section": "6 mobility", "tier": tier, "term": "%s (transfer region %d kb discounted)" % (term, disc),
                 "est": ex(fits["ptu"].params[term]), **ci3(fits, term), "n": len(A),
                 **{"p_" + k: v for k, v in ps.items()}, "p_max": max(ps.values())}
            rows.append(r)
            print("   %-6s %-12s discount %2d kb: RR %.2f (%.2f-%.2f)  p PTU %-8.2g spp %-8.2g MOB %-8.2g %s"
                  % (tier, term, disc, r["est"], lo, hi, ps["ptu"], ps["species"], ps["mob"],
                     "p < 0.05 under all 3" if r["p_max"] < 0.05 else ""))
T6 = pd.DataFrame(rows)
T6["holm"] = multipletests(T6.p_max, method="holm")[1]
OUT.append(T6)
print("   robust after Holm over these %d tests: %s" % (len(T6), ", ".join(
    "%s/%s (Holm %.2g)" % (r.term, r.tier, r.holm) for _, r in T6.iterrows() if r.holm < 0.05) or "none"))
on_mob = {t: d.loc[d.predicted_mobility.isin(["conjugative", "mobilizable"]), c].sum() / d[c].sum()
          for t, c in TIERS.items()}
print("   share of EPS regions on transferable plasmids: all %.0f%%, strict %.0f%% (rCGC 53%%, BGC 58%%)"
      % (100 * on_mob["all"], 100 * on_mob["strict"]))

# ------------------------------------------------------------------------------ 7
# Plasmids > 1 Mb (115; pSymB-type and Ralstonia megaplasmids among them) hold half of all EPS
# regions and many rCGCs, and MOB-suite calls a third of them mobilizable. Sections 4 and 6 are
# rerun without them; a claim that holds only with them is a megaplasmid effect.
print("\n=== 7. sensitivity: sections 4 and 6 without plasmids > 1 Mb ===")
S7 = "7 sensitivity <=1 Mb"


def mobility(A, col, tier, lab, order_fe=True):
    zero = sorted(o for o, s in A.groupby("order") if s[col].sum() == 0)
    A = A[~A.order.isin(zero) & A.predicted_mobility.notna()].reset_index(drop=True)
    X = (pd.get_dummies(A.order, dtype=float).drop(columns=[REF]) if order_fe
         else pd.DataFrame(index=A.index))
    X["log_mb"] = A.log_mb
    for term in ["conjugative", "mobilizable"]:
        X[term] = (A.predicted_mobility == term).astype(float)
    X = sm.add_constant(X)
    fits = {k: glm(A[col].values.astype(float), X, A[c].values) for k, c in SCHEMES.items()}
    out = []
    for term in ["conjugative", "mobilizable"]:
        k_ev = int(A.loc[A.predicted_mobility == term, col].sum())
        if k_ev == 0:                      # no events in the class: RR not estimable, not a test
            print("   %-6s %-34s %-12s 0 EPS in class: not estimable" % (tier, lab, term))
            continue
        ps = {k: f.pvalues[term] for k, f in fits.items()}
        lo, hi = np.exp(fits["species"].conf_int().loc[term])
        r = {"section": S7, "tier": tier, "term": "%s, %s" % (term, lab), "est": ex(fits["ptu"].params[term]),
             **ci3(fits, term), "n": len(A), **{"p_" + k: v for k, v in ps.items()},
             "p_max": max(ps.values())}
        print("   %-6s %-34s %-12s RR %.2f (%.2f-%.2f)  EPS in class %3d  p PTU %-8.2g spp %-8.2g MOB %-8.2g %s"
              % (tier, lab, term, r["est"], lo, hi, k_ev, ps["ptu"], ps["species"], ps["mob"],
                 "p < 0.05 under all 3" if r["p_max"] < 0.05 else ""))
        out.append(r)
    return out


small = big[big.size_bp <= 1e6]
rows = []
for tier, col in TIERS.items():
    rows += mobility(small, col, tier, "mobility, 50 kb-1 Mb, order FE")
    rows += mobility(small[small.order == REF], col, tier, "mobility, 50 kb-1 Mb, %s only" % REF,
                     order_fe=False)
b50s = b50[b50.size_bp <= 1e6]
for tier, col in TIERS.items():
    rows.append(cooc(b50s, col, "n_rcgc", "EPS ~ any rCGC, 50 kb-1 Mb", tier, S7))
    rows.append(cooc(b50s, "n_rcgc", col, "rCGC ~ any EPS, 50 kb-1 Mb", tier, S7))
T7 = pd.DataFrame(rows)
T7["holm"] = multipletests(T7.p_max, method="holm")[1]
OUT.append(T7)
print("   robust after Holm over these %d tests: %s" % (len(T7), ", ".join(
    "%s/%s (Holm %.2g)" % (r.term, r.tier, r.holm) for _, r in T7.iterrows() if r.holm < 0.05) or "none"))
print("\n   section 3 without plasmids > 1 Mb: EPS rate by order vs %s (Holm within each tier)" % REF)
for tier, col in TIERS.items():
    zero = sorted(o for o, s in small.groupby("order") if s[col].sum() == 0)
    A = small[~small.order.isin(zero)].reset_index(drop=True)
    X = pd.get_dummies(A.order, dtype=float).drop(columns=[REF])
    X["log_mb"] = A.log_mb
    X = sm.add_constant(X)
    fits = {k: glm(A[col].values.astype(float), X, A[c].values) for k, c in SCHEMES.items()}
    rows = []
    for o in [c for c in X.columns if c not in ("const", "log_mb")]:
        ps = {k: f.pvalues[o] for k, f in fits.items()}
        lo, hi = np.exp(fits["species"].conf_int().loc[o])
        rows.append({"section": S7 + ", order rate", "tier": tier, "term": o, "est": ex(fits["ptu"].params[o]),
                     **ci3(fits, o), "n": int((A.order == o).sum()),
                     "eps": int(A[A.order == o][col].sum()), **{"p_" + k: v for k, v in ps.items()},
                     "p_max": max(ps.values())})
    T = pd.DataFrame(rows)
    T["holm"] = multipletests(T.p_max, method="holm")[1]
    OUT.append(T)
    print("   tier %s: %s EPS on %.0f Mb of %s; robust after Holm: %s" % (
        tier, A.loc[A.order == REF, col].sum(), A.loc[A.order == REF, "mb"].sum(), REF, ", ".join(
            "%s %.2f (%.2f-%.2f, Holm %.2g)" % (r.term, r.est, r.lo_species, r.hi_species, r.holm)
            for _, r in T.sort_values("est").iterrows() if r.holm < 0.05) or "none"))
print("   EPS regions on plasmids > 1 Mb: all %d of %d, strict %d of %d"
      % (d.loc[d.size_bp > 1e6, "n_eps_loose"].sum(), d.n_eps_loose.sum(),
         d.loc[d.size_bp > 1e6, "n_eps_strict"].sum(), d.n_eps_strict.sum()))

pd.concat(OUT, ignore_index=True).to_csv(D("eps", "eps_models.csv"), index=False, float_format="%.6g")
print("\nwrote derived/eps/eps_models.csv")
