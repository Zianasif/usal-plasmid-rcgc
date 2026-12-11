#!/usr/bin/env python3
"""Q6: do rCGCs form families across plasmids, and do they spread across lineages more
than BGCs do? BiG-SCAPE gene-cluster families (GCFs), statistics and figures.

usage: USAL_DERIVED=derived/run2 python3 scripts/bigscape_families.py

Input: two BiG-SCAPE 1.1.8 runs with identical settings (scripts/run_bigscape_subset.sh,
--mode auto --mix, cutoffs 0.30/0.50/0.70, no MIBiG) on core-trimmed regions
(scripts/trim_regions_to_core.py):
  work/bigscape_rcgc_core   the 1,507 run-2 rCGC regions
  work/bigscape_bgc_core    the 1,560 BGC regions of the 2023 paper
Trimmed, because on full regions the 10 kb flanks dominate rCGC comparisons (FINDINGS 9).
Both types are trimmed the same way, so the comparison is like for like. BGCs still get
BiG-SCAPE's biosynthetic anchor weighting and rCGCs cannot, which is a known asymmetry.

The unit is a cluster (rCGC or BGC region); a family is a BiG-SCAPE GCF in the mix network.
Per cluster, at each cutoff, the outcomes are properties of its family:
  in_family   the family has >= 2 members
  x_species   members in >= 2 species ("Genus sp. strain" labels collapsed to "Genus sp.",
              so unnamed strains never count as distinct species)
  x_genus     members in >= 2 genera   (the PRIMARY measure of spread across hosts)
  x_taxfam    members in >= 2 taxonomic families (genus boundaries inside Rhizobiaceae
              are contested; this level is immune to them)
  x_order     members in >= 2 orders
  x_mob       members on >= 2 MOB-suite plasmid clusters: the cluster sits on different
              plasmid backbones

Statistics (c0.30 is primary; 0.50 and 0.70 are reported as sensitivity):
  S1 coherence   do families follow the rule (rCGC) or product class (BGC)? Homogeneity,
                 completeness, ARI, and a 999-permutation p for ARI.
  S2 rCGC vs BGC family level (families >= 2 members): logit(spread) ~ type + log(size)
                 [+ log domain types], robust SEs; plus Fisher's exact test. Descriptive:
                 families are not independent (one plasmid carries several rCGCs).
  S2b            the test that counts: cluster level, logit(spread) ~ type + mobility +
                 log(Mb) + log(domain types) + order, SEs clustered four ways (as S3).
  S3 mobility    cluster level, per type: logit(x_genus) ~ mobility + log(Mb) + order,
                 SEs clustered on FAMILY (members share the outcome), species, PTU and
                 MOB cluster. Robust only if p < 0.05 under all four. Then pooled with
                 type x mobility: does mobility matter differently for rCGCs?
  S4 category    rCGCs: x_genus by substrate category, joint Wald test, four clusterings.
Genus synonyms folded: Ensifer -> Sinorhizobium, Shigella -> Escherichia.
With USAL_RCGC_KEEP set (KofamScan sensitivity), rCGC regions outside the keep list are
dropped after clustering and every family property is recomputed on the members left.

Writes derived/<run>/bigscape_clusters.csv, bigscape_families.csv, bigscape_stats.csv,
and figures/bigscape_*.png|svg each with a .csv of the plotted numbers.
"""
import glob
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import adjusted_rand_score, homogeneity_completeness_v_measure

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from usal_paths import DATA, REPO, derived, rcgc_keep  # noqa: E402

RUNS = {"rCGC": os.environ.get("USAL_BS_RCGC") or os.path.join(DATA, "work/bigscape_rcgc_core"),
        "BGC": os.environ.get("USAL_BS_BGC") or os.path.join(DATA, "work/bigscape_bgc_core")}
CUTS = ["0.30", "0.50", "0.70"]
MAIN = "0.30"
OUTCOMES = ["in_family", "x_species", "x_genus", "x_taxfam", "x_order", "x_mob"]
FIG = os.environ.get("USAL_FIGURES") or os.path.join(REPO, "figures")
os.makedirs(FIG, exist_ok=True)
rng = np.random.default_rng(20261210)
STATS = []          # rows of derived/bigscape_stats.csv


def note(section, item, **kw):
    STATS.append({"section": section, "item": item, **kw})


# ------------------------------------------------------------------------------ load
def mixdir(base):
    d = glob.glob(os.path.join(base, "output/network_files/*/mix"))
    if len(d) != 1:
        sys.exit("expected one mix folder under %s, found %d" % (base, len(d)))
    return d[0]


meta = pd.read_csv(derived("plasmid_master_table_ptu.csv"),
                   usecols=["accession", "size_bp", "order", "family", "genus", "species", "ptu_rs"])
meta = meta.rename(columns={"family": "tax_family"})
mob = pd.read_csv(derived("mobsuite_typing.csv"),
                  usecols=["accession", "predicted_mobility", "primary_cluster_id"])
meta = meta.merge(mob, on="accession", how="left")
# genus synonyms that would fake "cross-genus" sharing: Ensifer is Sinorhizobium, and
# Shigella sits inside Escherichia coli. Species follow.
SYN = {"Ensifer": "Sinorhizobium", "Shigella": "Escherichia"}
meta["genus"] = meta.genus.replace(SYN)
sp = meta.species.fillna("").astype(str).str.replace(r"^Ensifer ", "Sinorhizobium ", regex=True)
sp = sp.where(~sp.str.startswith("Shigella"), "Escherichia coli")
meta["species_n"] = np.where(sp.str.contains(r"\bsp\.", regex=True),
                             meta.genus.fillna("?").astype(str) + " sp.", sp)

pc = pd.read_csv(derived("rcgc_protoclusters.csv"))
pc["bgc"] = pc.accession + ".region" + pc.region.map("{:03d}".format)
KEEP = rcgc_keep()        # KofamScan sensitivity sets (USAL_RCGC_KEEP), as in analyse.py
if KEEP is not None:
    pc = pc[[(a, r, u) in KEEP for a, r, u in zip(pc.accession, pc.region, pc.rule)]]
lab_r = pc.groupby("bgc").agg(accession=("accession", "first"),
                              label=("rule", lambda s: ";".join(sorted(set(s)))),
                              category=("category", lambda s: ";".join(sorted(set(s)))))
lab_r["type"] = "rCGC"
bg = pd.read_csv(os.path.join(REPO, "derived/bgc_regions_2023.csv"))
lab_b = pd.DataFrame({"bgc": bg.file.str.replace(".gbk", "", regex=False),
                      "accession": bg.accession,
                      "label": bg.products.fillna("").map(lambda s: ";".join(sorted(set(s.split(";"))))),
                      "category": "BGC", "type": "BGC"}).set_index("bgc")
lab = pd.concat([lab_r, lab_b])

C = []
for t, base in RUNS.items():
    d = mixdir(base)
    x = None
    for c in CUTS:
        cl = pd.read_csv(os.path.join(d, "mix_clustering_c%s.tsv" % c), sep="\t")
        cl.columns = ["bgc", "fam_" + c]
        cl["fam_" + c] = t + ":" + cl["fam_" + c].astype(str)
        x = cl if x is None else x.merge(cl, on="bgc", how="outer")
    x["type"] = t
    C.append(x)
C = pd.concat(C, ignore_index=True)
if KEEP is not None:      # an rCGC region stays if any of its protoclusters is kept
    n0 = (C.type == "rCGC").sum()
    C = C[(C.type != "rCGC") | C.bgc.isin(lab_r.index)].reset_index(drop=True)
    print("   USAL_RCGC_KEEP: %d of %d rCGC regions kept; family properties recomputed on them"
          % ((C.type == "rCGC").sum(), n0))
# core complexity: distinct Pfam domain types BiG-SCAPE found in each cluster (cache/pfs)
ndom = {}
for t, base in RUNS.items():
    for f in glob.glob(os.path.join(base, "output/cache/pfs/*.pfs")):
        ndom[os.path.basename(f)[:-4]] = len(set(open(f).read().split()))
C["n_domtypes"] = C.bgc.map(ndom)
miss = set(lab.index[lab.type.isin(RUNS)]) - set(C.bgc)
C = C.merge(lab.drop(columns="type"), left_on="bgc", right_index=True, how="left")
C = C.merge(meta, on="accession", how="left")
print("=== input ===")
for t in RUNS:
    s = C[C.type == t]
    print("   %-4s clusters %d on %d plasmids; unlabelled %d; without metadata %d"
          % (t, len(s), s.accession.nunique(), s.label.isna().sum(), s.order.isna().sum()))
print("   expected clusters missing from the clustering files: %d" % len(miss))
assert C.label.notna().all() and C.order.notna().all()
C["log_mb"] = np.log(C.size_bp / 1e6)
C["log_ndom"] = np.log(C.n_domtypes.fillna(1).clip(lower=1))
print("   distinct Pfam domain types per cluster, median (IQR): " + "; ".join(
    "%s %d (%d-%d)" % (t, C[C.type == t].n_domtypes.median(), C[C.type == t].n_domtypes.quantile(.25),
                       C[C.type == t].n_domtypes.quantile(.75)) for t in RUNS))
C["cl_ptu"] = C.ptu_rs.where(C.ptu_rs.notna(), "solo:" + C.accession)
C["cl_mob"] = C.primary_cluster_id.where(C.primary_cluster_id.notna(), "solo:" + C.accession)
C["conj"] = (C.predicted_mobility == "conjugative").astype(float)
C["mobz"] = (C.predicted_mobility == "mobilizable").astype(float)
C["rcgc"] = (C.type == "rCGC").astype(float)

# ------------------------------------------------------------------- family properties
F_all = []
for c in CUTS:
    g = C.groupby("fam_" + c)
    F = pd.DataFrame({"size": g.size(), "n_plasmids": g.accession.nunique(),
                      "n_species": g.species_n.nunique(), "n_genus": g.genus.nunique(),
                      "n_taxfam": g.tax_family.nunique(),
                      "n_order": g.order.nunique(), "n_mob": g.cl_mob.nunique(),
                      "n_ptu": g.ptu_rs.nunique(),
                      "top_label": g.label.agg(lambda s: s.value_counts().index[0]),
                      "label_purity": g.label.agg(lambda s: s.value_counts().iloc[0] / len(s)),
                      "type": g.type.first(), "mean_domtypes": g.n_domtypes.mean()})
    F["cut"] = c
    F["in_family"] = F["size"] >= 2
    F["x_species"], F["x_genus"] = F.n_species >= 2, F.n_genus >= 2
    F["x_order"], F["x_mob"] = F.n_order >= 2, F.n_mob >= 2
    F["x_taxfam"] = F.n_taxfam >= 2
    for o in OUTCOMES:
        C["%s_%s" % (o, c)] = C["fam_" + c].map(F[o]).astype(int)
    C["famsize_" + c] = C["fam_" + c].map(F["size"])
    F_all.append(F.rename_axis("family").reset_index())
F_all = pd.concat(F_all, ignore_index=True)
C.to_csv(derived("bigscape_clusters.csv"), index=False)
F_all.to_csv(derived("bigscape_families.csv"), index=False)


# ------------------------------------------------------------------------ helpers
def boot_share(df, col, famcol, reps=2000):
    """Share of clusters with col == 1, 95% CI resampling whole families."""
    g = df.groupby(famcol)[col].agg(["sum", "size"])
    k, n = g["sum"].values, g["size"].values
    w = rng.multinomial(len(g), np.full(len(g), 1 / len(g)), size=reps)
    b = (w @ k) / (w @ n)
    return k.sum() / n.sum(), np.percentile(b, 2.5), np.percentile(b, 97.5)


def fit(y, X, groups=None):
    m = sm.GLM(y, X, family=sm.families.Binomial())
    if groups is None:
        return m.fit(cov_type="HC1")
    return m.fit(cov_type="cluster", cov_kwds={"groups": pd.factorize(groups)[0]})


def design(df, terms, y=None, order_min=30):
    """Fixed effects for orders with >= order_min clusters. With y given, an order whose
    clusters are all 0 or all 1 is perfectly separated (its coefficient runs off to
    infinity), so it is folded into "Other" instead of getting its own dummy."""
    X = pd.DataFrame({"const": 1.0}, index=df.index)
    for t in terms:
        X[t] = df[t].astype(float)
    big = df.order.value_counts()
    keep = list(big[big >= order_min].index)
    if y is not None:
        m = pd.Series(y, index=df.index).groupby(df.order).mean()
        keep = [o for o in keep if 0 < m[o] < 1]
    o = df.order.where(df.order.isin(keep), "Other")
    ref = o.value_counts().index[0]
    for lv in sorted(set(o) - {ref}):
        X["o:" + lv] = (o == lv).astype(float)
    return X, ref


SCHEMES = {"family": None, "species": "species_n", "PTU": "cl_ptu", "MOB": "cl_mob"}

# --------------------------------------------------------------------- S0 structure
print("\n=== S0. family structure ===")
print("   %-4s %5s %7s %9s %10s %8s %8s %9s" % ("type", "cut", "clusters", "families",
                                               "singletons", "max size", "in 2+", "in 10+"))
for t in RUNS:
    for c in CUTS:
        F = F_all[(F_all.type == t) & (F_all.cut == c)]
        s = C[C.type == t]
        print("   %-4s %5s %7d %9d %9.0f%% %8d %7.0f%% %8.0f%%"
              % (t, c, len(s), len(F), 100 * (F["size"] == 1).sum() / len(s), F["size"].max(),
                 100 * s["in_family_" + c].mean(), 100 * (s["famsize_" + c] >= 10).mean()))
        note("S0", "%s c%s" % (t, c), families=len(F), singleton_pct=100 * (F["size"] == 1).sum() / len(s),
             in_family_pct=100 * s["in_family_" + c].mean(), max_size=int(F["size"].max()))

# --------------------------------------------------------------------- S1 coherence
print("\n=== S1. do families follow the rule (rCGC) / product class (BGC)? (c%s) ===" % MAIN)
print("   labels: rCGC = rule set of the region, BGC = antiSMASH product set")
for t in RUNS:
    s = C[C.type == t]
    lab_codes = pd.factorize(s.label)[0]
    fam_codes = pd.factorize(s["fam_" + MAIN])[0]
    h, comp, v = homogeneity_completeness_v_measure(lab_codes, fam_codes)
    ari = adjusted_rand_score(lab_codes, fam_codes)
    perm = np.array([adjusted_rand_score(rng.permutation(lab_codes), fam_codes) for _ in range(999)])
    p = (1 + (perm >= ari).sum()) / 1000
    F = F_all[(F_all.type == t) & (F_all.cut == MAIN) & (F_all["size"] >= 2)]
    pure = (F.label_purity == 1).mean()
    print("   %-4s homogeneity %.2f  completeness %.2f  ARI %.3f (permutation p = %.3g, null mean %.4f)"
          "  | families >= 2 with one label: %.0f%%" % (t, h, comp, ari, p, perm.mean(), 100 * pure))
    note("S1", t, homogeneity=h, completeness=comp, ari=ari, p_perm=p, pure_family_pct=100 * pure)

# ------------------------------------------------------------- S2 rCGC vs BGC spread
print("\n=== S2. spread across lineages: rCGC vs BGC ===")
print("   cluster level: share of clusters whose family spans >= 2 of ... (95% CI, family bootstrap)")
print("   family level (families >= 2): logit(spread) ~ rCGC + log(family size), robust SEs; Fisher;")
print("   then + log(mean distinct domain types), and only families with >= 3 domain types")
S2 = []
for c in CUTS:
    for o in OUTCOMES[1:]:
        row = {"cut": c, "outcome": o}
        for t in RUNS:
            sh, lo, hi = boot_share(C[C.type == t], "%s_%s" % (o, c), "fam_" + c)
            row.update({t: sh, t + "_lo": lo, t + "_hi": hi})
        F = F_all[(F_all.cut == c) & (F_all["size"] >= 2)].copy()
        X = pd.DataFrame({"const": 1.0, "rcgc": (F.type == "rCGC").astype(float),
                          "log_size": np.log(F["size"])})
        r = fit(F[o].astype(float).values, X)
        # core complexity: big, many-domain cores need more shared genes to fall in one family
        X2 = X.assign(log_dom=np.log(F.mean_domtypes.clip(lower=1)))
        r2 = fit(F[o].astype(float).values, X2)
        F3 = F[F.mean_domtypes >= 3]
        X3 = pd.DataFrame({"const": 1.0, "rcgc": (F3.type == "rCGC").astype(float),
                           "log_size": np.log(F3["size"]), "log_dom": np.log(F3.mean_domtypes)})
        r3 = fit(F3[o].astype(float).values, X3)
        tab = pd.crosstab(F.type == "rCGC", F[o])
        fisher = stats.fisher_exact(tab.values)[1] if tab.shape == (2, 2) else np.nan
        row.update({"fam_rcgc": int((F.type == "rCGC").sum()), "fam_bgc": int((F.type == "BGC").sum()),
                    "fam_share_rcgc": F[F.type == "rCGC"][o].mean(),
                    "fam_share_bgc": F[F.type == "BGC"][o].mean(),
                    "or_rcgc": np.exp(r.params["rcgc"]), "p_logit": r.pvalues["rcgc"],
                    "or_lo": np.exp(r.conf_int().loc["rcgc", 0]), "or_hi": np.exp(r.conf_int().loc["rcgc", 1]),
                    "p_fisher": fisher,
                    "or_adj": np.exp(r2.params["rcgc"]), "p_adj": r2.pvalues["rcgc"],
                    "or_adj_lo": np.exp(r2.conf_int().loc["rcgc", 0]),
                    "or_adj_hi": np.exp(r2.conf_int().loc["rcgc", 1]),
                    "n_fam_3dom": len(F3), "or_3dom": np.exp(r3.params["rcgc"]), "p_3dom": r3.pvalues["rcgc"]})
        S2.append(row)
        if c == MAIN or o == "x_genus":
            print("   c%s %-9s clusters: rCGC %4.1f%% (%4.1f-%4.1f)  BGC %4.1f%% (%4.1f-%4.1f) | families:"
                  " rCGC %4.1f%% of %d, BGC %4.1f%% of %d; OR %.2f (%.2f-%.2f) p %.2g, Fisher %.2g"
                  % (c, o, 100 * row["rCGC"], 100 * row["rCGC_lo"], 100 * row["rCGC_hi"],
                     100 * row["BGC"], 100 * row["BGC_lo"], 100 * row["BGC_hi"],
                     100 * row["fam_share_rcgc"], row["fam_rcgc"], 100 * row["fam_share_bgc"],
                     row["fam_bgc"], row["or_rcgc"], row["or_lo"], row["or_hi"], row["p_logit"],
                     row["p_fisher"]))
            print("   %18s + core domain types: OR %.2f (%.2f-%.2f) p %.2g | only families with >= 3"
                  " domain types (%d): OR %.2f p %.2g"
                  % ("", row["or_adj"], row["or_adj_lo"], row["or_adj_hi"], row["p_adj"],
                     row["n_fam_3dom"], row["or_3dom"], row["p_3dom"]))
S2 = pd.DataFrame(S2)
for _, r in S2.iterrows():
    note("S2", "%s c%s" % (r.outcome, r.cut), **{k: r[k] for k in S2.columns if k not in ("cut", "outcome")})


def four_way(df, outcome, terms, cut=MAIN, extra_terms=()):
    """Cluster-level logit with order FE; SEs clustered on family / species / PTU / MOB."""
    y = df[outcome].astype(float).values
    X, _ = design(df, list(terms) + list(extra_terms), y)
    out = {}
    for k, col in SCHEMES.items():
        groups = df["fam_" + cut] if col is None else df[col]
        out[k] = fit(y, X, groups.values)
    return out


# The family-level test above treats families as independent, but one plasmid (pSymB, say)
# carries several rCGCs in several families. The test that counts is at cluster level,
# with SEs clustered on lineage, like every other result in this project.
print("\n   S2b. cluster level, the test that counts: logit(spread) ~ rCGC + mobility + log(Mb)"
      " + log(domain types) + order;")
print("   p with SEs clustered on family / species / PTU / MOB; robust = all four < 0.05")
S2b = []
for c in CUTS:
    for o in OUTCOMES[1:]:
        for adj in (("base", ()), ("+famsize", ("log_famsize",))):
            if adj[0] != "base" and not (c == MAIN and o in ("x_genus", "x_taxfam")):
                continue
            C["log_famsize"] = np.log(C["famsize_" + c])
            res = four_way(C, "%s_%s" % (o, c), ["rcgc", "conj", "mobz", "log_mb", "log_ndom"], c, adj[1])
            ps = {k: r.pvalues["rcgc"] for k, r in res.items()}
            orr = np.exp(res["family"].params["rcgc"])
            lo, hi = np.exp(res["family"].conf_int().loc["rcgc"].values)
            rob = max(ps.values()) < 0.05
            S2b.append({"cut": c, "outcome": o, "model": adj[0], "or": orr, "lo": lo, "hi": hi,
                        **{"p_" + k: v for k, v in ps.items()}, "p_max": max(ps.values()), "robust": rob})
            if c == MAIN or o in ("x_genus", "x_taxfam"):
                print("   c%s %-9s %-9s OR %5.2f (%.2f-%.2f) | p fam %-8.2g spp %-8.2g PTU %-8.2g MOB %-8.2g %s"
                      % (c, o, adj[0], orr, lo, hi, ps["family"], ps["species"], ps["PTU"], ps["MOB"],
                         "robust" if rob else ""))
S2b = pd.DataFrame(S2b)
for _, r in S2b.iterrows():
    note("S2b", "%s c%s %s" % (r.outcome, r.cut, r.model),
         **{k: r[k] for k in S2b.columns if k not in ("cut", "outcome", "model")})

# ------------------------------------------------------------- S3 mobility and spread
print("\n=== S3. is cross-genus sharing linked to plasmid mobility? (c%s) ===" % MAIN)
print("   logit(x_genus) ~ conjugative + mobilizable (vs non-mobilizable) + log(Mb) + log(domain types) + order")
print("   OR, then p with SEs clustered on family / species / PTU / MOB; robust = all four < 0.05")
S3 = []


def s3_fit(df, label, outcome, extra=()):
    y = df[outcome].astype(float).values
    X, ref = design(df, ["conj", "mobz", "log_mb", "log_ndom"] + list(extra), y)
    res = {}
    for k, col in SCHEMES.items():
        groups = df["fam_" + MAIN] if col is None else df[col]
        try:
            res[k] = fit(y, X, groups.values)
        except Exception as e:      # separation or singular design
            print("   %s: %s fit failed under %s clustering: %s" % (label, outcome, k, e))
            return None
    terms = ["conj", "mobz"] + list(extra)
    for term in terms:
        ps = {k: r.pvalues[term] for k, r in res.items()}
        rob = max(ps.values()) < 0.05
        orr = np.exp(res["family"].params[term])
        lo, hi = np.exp(res["family"].conf_int().loc[term].values)
        print("   %-26s %-10s OR %5.2f (%.2f-%.2f) | p fam %-8.2g spp %-8.2g PTU %-8.2g MOB %-8.2g %s"
              % (label, term, orr, lo, hi, ps["family"], ps["species"], ps["PTU"], ps["MOB"],
                 "robust" if rob else ""))
        S3.append({"model": label, "outcome": outcome, "term": term, "or": orr, "lo": lo, "hi": hi,
                   **{"p_" + k: v for k, v in ps.items()}, "robust": rob, "n": len(df)})
    return res


for t in RUNS:
    s = C[(C.type == t) & C.predicted_mobility.notna()]
    s3_fit(s, "%s, x_genus" % t, "x_genus_" + MAIN)
for t in RUNS:
    s = C[(C.type == t) & C.predicted_mobility.notna()]
    s3_fit(s, "%s, x_species" % t, "x_species_" + MAIN)
P = C[C.predicted_mobility.notna()].copy()
P["rcgc"] = (P.type == "rCGC").astype(float)
P["rcgc_x_conj"], P["rcgc_x_mobz"] = P.rcgc * P.conj, P.rcgc * P.mobz
print("   pooled, type x mobility (does mobility relate differently to rCGC spread?):")
s3_fit(P, "pooled, x_genus", "x_genus_" + MAIN, extra=("rcgc", "rcgc_x_conj", "rcgc_x_mobz"))
for c in ["0.50", "0.70"]:
    for t in RUNS:
        s = C[(C.type == t) & C.predicted_mobility.notna()]
        yc = s["x_genus_" + c].astype(float).values
        X, _ = design(s, ["conj", "mobz", "log_mb", "log_ndom"], yc)
        r = fit(yc, X, s["fam_" + c].values)
        print("   sensitivity c%s %-4s conj OR %.2f p(fam) %.2g | mobz OR %.2f p(fam) %.2g"
              % (c, t, np.exp(r.params["conj"]), r.pvalues["conj"], np.exp(r.params["mobz"]),
                 r.pvalues["mobz"]))
        note("S3 sensitivity", "%s c%s" % (t, c), or_conj=np.exp(r.params["conj"]),
             p_conj=r.pvalues["conj"], or_mobz=np.exp(r.params["mobz"]), p_mobz=r.pvalues["mobz"])
S3 = pd.DataFrame(S3)
for _, r in S3.iterrows():
    note("S3", "%s: %s" % (r.model, r.term), **{k: r[k] for k in S3.columns if k not in ("model", "term")})

# --------------------------------------------------------------- S4 substrate category
print("\n=== S4. rCGCs: which substrate categories spread across genera? (c%s) ===" % MAIN)
R_all = C[(C.type == "rCGC") & ~C.category.str.contains(";")].copy()
cats = R_all.category.value_counts()
# a category with no cross-genus rCGC (or only cross-genus ones) is perfectly separated:
# reported, not tested
rate = R_all.groupby("category")["x_genus_" + MAIN].mean()
sep = sorted(rate[(rate == 0) | (rate == 1)].index)
R = R_all[~R_all.category.isin(sep)]
tc = R.category.value_counts()
X = pd.DataFrame({"const": 1.0, "log_mb": R.log_mb, "log_ndom": R.log_ndom}, index=R.index)
for k in tc.index[1:]:
    X["c:" + k] = (R.category == k).astype(float)
idx = [i for i, cname in enumerate(X.columns) if cname.startswith("c:")]
pj4 = {}
for k, col in SCHEMES.items():
    groups = R["fam_" + MAIN] if col is None else R[col]
    r = fit(R["x_genus_" + MAIN].astype(float).values, X, groups.values)
    b = r.params.values[idx]
    V = r.cov_params().values[np.ix_(idx, idx)]
    wk = float(b @ np.linalg.pinv(V) @ b)
    pj4[k] = (wk, stats.chi2.sf(wk, len(idx)))
w, pj = max(pj4.values(), key=lambda v: v[1])
print("   single-category rCGCs: %d (multi-category regions left out: %d)"
      % (len(R_all), (C.type == "rCGC").sum() - len(R_all)))
print("   joint Wald, category differs (adjusted for log Mb and domain types), %d df: " % len(idx)
      + " | ".join("%s chi2 %.1f p %.2g" % (k, v[0], v[1]) for k, v in pj4.items())
      + "  -> max p %.2g%s" % (pj, "  robust" if pj < 0.05 else ""))
print("   not in the test (no variation, perfectly separated): %s" % (", ".join(sep) or "-"))
note("S4", "joint Wald", df=len(idx), p_max=pj, **{"p_" + k: v[1] for k, v in pj4.items()})
S4 = []
for k in cats.index:
    sh, lo, hi = boot_share(R_all[R_all.category == k], "x_genus_" + MAIN, "fam_" + MAIN)
    S4.append({"category": k, "n": int(cats[k]), "share": sh, "lo": lo, "hi": hi})
    print("   %-13s n=%4d  cross-genus %4.1f%% (%4.1f-%4.1f)" % (k, cats[k], 100 * sh, 100 * lo, 100 * hi))
S4 = pd.DataFrame(S4).sort_values("share")

# top cross-genus rCGC families, for the text
print("\n   largest rCGC families spanning >= 2 genera (c%s):" % MAIN)
F = F_all[(F_all.type == "rCGC") & (F_all.cut == MAIN) & F_all.x_genus].sort_values("size", ascending=False)
for fam, f in F.head(12).set_index("family").iterrows():
    s = C[C["fam_" + MAIN] == fam]
    print("   %-11s n=%3d  %-34s genera %2d orders %d MOB cl %2d | %s | mobility %s"
          % (fam, f["size"], f.top_label[:34], f.n_genus, f.n_order, f.n_mob,
             ", ".join(s.genus.value_counts().head(4).index),
             "/".join("%s %d" % (k[:4], v) for k, v in s.predicted_mobility.value_counts().items())))

pd.DataFrame(STATS).to_csv(derived("bigscape_stats.csv"), index=False, float_format="%.6g")

# =================================================================== figures
# Reference palette (dataviz skill): slots 1-3 validated all-pairs, light surface.
# Orange and aqua sit below 3:1 on white, hence legends, direct labels and a CSV per figure.
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
COL = {"rCGC": "#257de0", "BGC": "#f47230"}
MOBCOL = {"conjugative": "#257de0", "mobilizable": "#f47230", "non-mobilizable": "#00b894"}
plt.rcParams.update({"font.family": "sans-serif", "font.size": 9, "axes.edgecolor": AXIS,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.titlesize": 10, "axes.titleweight": "bold",
                     "axes.titlecolor": INK, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.linewidth": 0.8, "legend.frameon": False, "svg.fonttype": "none"})


def save(fig, name, table):
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(FIG, "%s.%s" % (name, ext)), dpi=200, bbox_inches="tight",
                    facecolor="white")
    table.to_csv(os.path.join(FIG, name + ".csv"), index=False, float_format="%.4f")
    plt.close(fig)
    print("   figures/%s.png|svg|csv" % name)


def grid(ax, axis="y"):
    ax.grid(axis=axis, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def ptxt(p):
    return "p < 0.001" if p < 0.001 else "p = %.2g" % p


print("\n=== figures ===")
# Fig 1: family size structure, small multiples by cutoff
bins = [(1, 1, "singleton"), (2, 4, "2-4"), (5, 9, "5-9"), (10, 10 ** 6, "10+")]
rows = []
for c in CUTS:
    for t in RUNS:
        s = C[C.type == t]
        for lo, hi, nm in bins:
            rows.append({"cut": c, "type": t, "family_size": nm,
                         "pct_clusters": 100 * s["famsize_" + c].between(lo, hi).mean()})
T1 = pd.DataFrame(rows)
fig, axes = plt.subplots(1, 3, figsize=(9.2, 3.0), sharey=True)
xx = np.arange(len(bins))
for ax, c in zip(axes, CUTS):
    for j, t in enumerate(RUNS):
        v = T1[(T1.cut == c) & (T1.type == t)].pct_clusters.values
        ax.bar(xx + (j - 0.5) * 0.38, v, width=0.36, color=COL[t], edgecolor="white", linewidth=1,
               label=t + "s")
    ax.set_xticks(xx, [b[2] for b in bins])
    ax.set_title("cutoff %s" % c, loc="left")
    ax.set_xlabel("family size (clusters)")
    grid(ax)
axes[0].set_ylabel("% of clusters")
axes[0].legend(loc="upper right")
fig.suptitle("BiG-SCAPE gene-cluster families: rCGCs vs BGCs (core-trimmed, same settings)",
             x=0.01, ha="left", fontsize=10, color=INK, fontweight="bold", y=1.04)
save(fig, "bigscape_family_sizes", T1)

# Fig 2: spread across lineages, c0.30, with the family-level test
lab2 = {"x_species": ">= 2 species", "x_genus": ">= 2 genera", "x_taxfam": ">= 2 taxonomic families",
        "x_order": ">= 2 orders", "x_mob": ">= 2 plasmid backbones\n(MOB clusters)"}
T2 = S2[S2.cut == MAIN].set_index("outcome").loc[list(lab2)].reset_index()
T2 = T2.merge(S2b[(S2b.cut == MAIN) & (S2b.model == "base")][["outcome", "or", "p_max", "robust"]],
              on="outcome", how="left")
fig, ax = plt.subplots(figsize=(7.2, 3.6))
yy = np.arange(len(T2))[::-1]
for j, t in enumerate(RUNS):
    off = 0.16 if j == 0 else -0.16
    ax.errorbar(100 * T2[t], yy + off, xerr=[100 * (T2[t] - T2[t + "_lo"]), 100 * (T2[t + "_hi"] - T2[t])],
                fmt="o", ms=6, color=COL[t], ecolor=COL[t], elinewidth=1.5, capsize=0,
                mec="white", mew=1, label=t + "s")
xmax = 100 * max(T2.rCGC_hi.max(), T2.BGC_hi.max())
for y, (_, r) in zip(yy, T2.iterrows()):
    ax.text(xmax * 1.06, y, "OR %.2f, max %s" % (r["or"], ptxt(r.p_max)), va="center",
            color=INK if r.robust else INK2, fontsize=8, fontweight="bold" if r.robust else "normal")
ax.set_yticks(yy, [lab2[o] for o in T2.outcome])
ax.set_xlim(0, xmax * 1.45)
ax.set_xlabel("% of clusters in a family spanning ...  (95% CI, family bootstrap)")
ax.set_title("Spread across hosts and plasmids, cutoff %s" % MAIN, loc="left", pad=22)
ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=2, borderaxespad=0.2)
grid(ax, "x")
ax.text(0, -0.24, "Right: odds ratio rCGC vs BGC per cluster, adjusted for plasmid size, core domain types, mobility and"
        " order;\np = largest over SEs clustered on family / species / PTU / MOB cluster. Bold: p < 0.05 under all four.",
        transform=ax.transAxes, color=INK2, fontsize=7.5, va="top")
save(fig, "bigscape_spread", T2)

# Fig 3: cross-genus sharing by mobility class, per type
rows = []
for t in RUNS:
    for m in MOBCOL:
        s = C[(C.type == t) & (C.predicted_mobility == m)]
        sh, lo, hi = boot_share(s, "x_genus_" + MAIN, "fam_" + MAIN)
        rows.append({"type": t, "mobility": m, "n": len(s), "share": sh, "lo": lo, "hi": hi})
T3 = pd.DataFrame(rows)
fig, ax = plt.subplots(figsize=(6.4, 3.0))
xx = np.arange(len(MOBCOL))
for j, t in enumerate(RUNS):
    s = T3[T3.type == t]
    ax.errorbar(xx + (j - 0.5) * 0.22, 100 * s.share, yerr=[100 * (s.share - s.lo), 100 * (s.hi - s.share)],
                fmt="o", ms=6, color=COL[t], elinewidth=1.5, capsize=0, mec="white", mew=1, label=t + "s")
ax.set_xticks(xx, ["%s" % m for m in MOBCOL])
ax.set_ylabel("% in cross-genus families")
ax.set_ylim(bottom=0)
ax.set_title("Cross-genus sharing by plasmid mobility (MOB-suite), cutoff %s" % MAIN, loc="left")
grid(ax)
ax.legend(loc="upper right")
s3 = S3[(S3.outcome == "x_genus_" + MAIN) & S3.term.isin(["conj", "mobz"]) & S3.model.str.endswith("x_genus")]
txt = []
for t in RUNS:
    for term, nm in [("conj", "conjugative"), ("mobz", "mobilizable")]:
        r = s3[(s3.model == "%s, x_genus" % t) & (s3.term == term)]
        if len(r):
            r = r.iloc[0]
            txt.append("%s %s vs non-mob: OR %.2f, max p %.2g%s" % (t, nm, r["or"],
                       max(r.p_family, r.p_species, r.p_PTU, r.p_MOB), " (robust)" if r.robust else ""))
ax.text(0, -0.22, "\n".join(txt) + "\nadjusted for log size, core domain types and order; p = largest over family/species/PTU/MOB clustering",
        transform=ax.transAxes, color=INK2, fontsize=7.5, va="top")
save(fig, "bigscape_mobility", T3)

# Fig 4: substrate categories
fig, ax = plt.subplots(figsize=(5.6, 2.9))
yy = np.arange(len(S4))
ax.barh(yy, 100 * S4.share, height=0.55, color=COL["rCGC"], edgecolor="white", linewidth=1)
ax.errorbar(100 * S4.share, yy, xerr=[100 * (S4.share - S4.lo), 100 * (S4.hi - S4.share)], fmt="none",
            ecolor=INK2, elinewidth=1, capsize=0)
for y, v in zip(yy, S4.share):
    if v == 0:
        ax.text(0.5, y, "0%", va="center", color=INK2, fontsize=7.5)
ax.set_yticks(yy, ["%s (n=%d)" % (k, n) for k, n in zip(S4.category, S4.n)])
ax.set_xlabel("% of rCGCs in cross-genus families (95% CI)")
ax.set_title("rCGCs by substrate category, cutoff %s" % MAIN, loc="left")
ax.text(0, -0.30, "joint test, category differs: max %s over family/species/PTU/MOB clustering (adjusted for log size and domain types)%s"
        % (ptxt(pj), ("; not tested (no variation): " + ", ".join(sep)) if sep else ""),
        transform=ax.transAxes, color=INK2, fontsize=7.5)
grid(ax, "x")
save(fig, "bigscape_categories", S4)

# Fig 5: the rCGC family network, nodes coloured by mobility
d = mixdir(RUNS["rCGC"])
pre = os.path.join(derived("."), "bigscape_rcgc_layout")
py = "/home/zian/micromamba/envs/bigscape/bin/python"
sys.stdout.flush()
subprocess.run([py, os.path.join(REPO, "scripts/bigscape_layout.py"),
                os.path.join(d, "mix_c%s.network" % MAIN), os.path.join(d, "mix_clustering_c%s.tsv" % MAIN),
                pre, "5"], check=True)
N = pd.read_csv(pre + ".nodes.csv")
E = pd.read_csv(pre + ".edges.csv")
N["bgc_key"] = N.bgc
N = N.merge(C[C.type == "rCGC"][["bgc", "predicted_mobility", "label", "fam_" + MAIN]], on="bgc", how="left")
xy = N.set_index("bgc")[["x", "y"]]
wspan, hspan = N.x.max() - N.x.min(), N.y.max() - N.y.min()
fig, ax = plt.subplots(figsize=(10, max(3.5, 10 * (hspan + 2) / (wspan + 2))))
for _, e in E.iterrows():
    (x1, y1), (x2, y2) = xy.loc[e.a].values, xy.loc[e.b].values
    ax.plot([x1, x2], [y1, y2], color="#c2c2c2", linewidth=0.4, zorder=1)
for m, col in MOBCOL.items():
    s = N[N.predicted_mobility == m]
    ax.scatter(s.x, s.y, s=16, color=col, edgecolors="white", linewidths=0.5, zorder=2,
               label="%s (%d)" % (m, len(s)))
Fr = F_all[(F_all.type == "rCGC") & (F_all.cut == MAIN)]
Fm = Fr[Fr["size"] >= 5].set_index("family")
# direct labels on the largest families only, under each family's own shape
big_f = Fm.sort_values("size", ascending=False).head(10)
for fam in big_f.index:
    s = N[N["fam_" + MAIN] == fam]
    f = Fm.loc[fam]
    ax.text((s.x.min() + s.x.max()) / 2, s.y.min() - 0.25,
            "%s\nn=%d, %d %s" % (f.top_label.split(";")[0].replace("_", " "), f["size"], f.n_genus,
                                 "genus" if f.n_genus == 1 else "genera"),
            ha="center", va="top", fontsize=6.3, color=INK, linespacing=1.1)
n_single = int((Fr["size"] == 1).sum())
n_small = int(Fr["size"].between(2, 4).sum())
ax.set_title("rCGC gene-cluster families with 5+ members, cutoff %s" % MAIN, loc="left", pad=30)
ax.text(0, 1.005, "BiG-SCAPE on core-trimmed regions. %d families, %d of %d rCGCs (%.0f%%); not drawn: %d families"
        " of 2-4 and %d singletons.\nLabelled: the %d largest. Edges: BiG-SCAPE links within a family."
        % (len(Fm), int(Fm["size"].sum()), int(Fr["size"].sum()), 100 * Fm["size"].sum() / Fr["size"].sum(),
           n_small, n_single, len(big_f)), transform=ax.transAxes, color=INK2, fontsize=7.5, va="bottom")
ax.legend(loc="lower right", title="plasmid mobility", title_fontsize=8, fontsize=8, markerscale=1.4)
ax.set_axis_off()
save(fig, "bigscape_rcgc_network", N.drop(columns=["bgc_key"]))
print("\nwrote %s, %s, %s" % (derived("bigscape_clusters.csv"), derived("bigscape_families.csv"),
                              derived("bigscape_stats.csv")))
