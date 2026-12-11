#!/usr/bin/env python3
"""Precision check on the rCGC calls: do the rule genes carry the KEGG function the rule claims?

usage: kofam_support.py [run1|run2] [kofam detail-tsv]

KofamScan assigns KOs with KOfam's per-KO adaptive thresholds, independently of both
rhizoSMASH (Pfam/TIGRFAM rules) and Prokka (UniProt/ISfinder/HAMAP names). Each rCGC is
scored against derived/rule_expected_kos.csv (scripts/rule_expected_kos.py):

  anchor_core     a gene the rule itself required carries an anchor KO: the rule's defining
                  enzyme is really there and really is the gene that fired. THE test.
  anchor_region   an anchor KO anywhere in the region (supporting genes and flanks too):
                  the enzyme is present, though maybe not the gene that triggered the rule.
  frac_expected   share of the rule's core genes whose KO is anchor or pathway for the rule.
  frac_with_ko    share of core genes with any KO above threshold (annotation coverage).
  state           one word per rCGC, because "no anchor" mixes two things:
                    supported     anchor KO on a core gene
                    consistent    no anchor, but a core gene carries a pathway KO
                    contradicted  core genes carry KOs, none of them expected for the rule:
                                  KOfam says the genes are something else
                    silent        no core gene has any KO above threshold: no evidence
                                  either way (KOfam thresholds are strict)

Per rule the share of rCGCs with anchor_core gives a support class:
  supported >= 80%,  partial 50-80%,  weak < 50%,  uncurated (no anchor; Tyramine_Dopamine).
Those cut-offs are a convention for reading the table, not a statistical test. "weak" means
the rule's genes are mostly something else, so its counts should not be read as that
pathway; the per-rule top KOs and Prokka products say what they are instead.

Writes derived/rcgc_kofam_support.csv (one row per rCGC = accession x region x rule),
derived/rule_kofam_support.csv (one row per rule), and two keep lists for rerunning the
analyses on KOfam-filtered counts: rcgc_keep_nocontra.csv, rcgc_keep_anchor.csv.
"""
import os
import sys

import pandas as pd

from usal_paths import KOFAM, derived

RUN = sys.argv[1] if len(sys.argv) > 1 else "run2"
DETAIL = sys.argv[2] if len(sys.argv) > 2 else os.path.join(KOFAM, RUN, "kofam.detail.tsv")


def read_kofam(path):
    """Significant hits (KofamScan marks them '*'): protein -> {KO: score}, best first."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or f[0].strip() != "*":
                continue
            rows.append((f[1], f[2], float(f[4]), f[6]))
    H = pd.DataFrame(rows, columns=["protein_id", "ko", "score", "ko_definition"])
    return H.sort_values(["protein_id", "score"], ascending=[True, False])


G = pd.read_csv(derived("rcgc_region_genes_%s.csv" % RUN)).fillna("")
E = pd.read_csv(derived("rule_expected_kos.csv")).fillna("")
H = read_kofam(DETAIL)
print("%s: %d proteins in rCGC regions; %d carry a KO above threshold (%.1f%%)"
      % (RUN, len(G), H.protein_id.nunique(), 100 * H.protein_id.nunique() / len(G)))

kos = H.groupby("protein_id").ko.apply(list).to_dict()       # all significant KOs per gene
best = H.drop_duplicates("protein_id").set_index("protein_id")
anchor = E[E.tier == "anchor"].groupby("rule").ko.apply(set).to_dict()
expected = E[E.tier.isin(["anchor", "pathway"])].groupby("rule").ko.apply(set).to_dict()
uncurated = set(E.rule[E.tier == "none"])

# one row per (gene, rule it is core for); a gene can be core for several rules
core = G[G.gene_kind == "catabolic"].assign(rule=lambda d: d.rule.str.split(";")).explode("rule")
core = core[core.rule != ""]
region_kos = G.groupby(["accession", "region"]).protein_id.apply(
    lambda ps: set(k for p in ps for k in kos.get(p, []))).to_dict()

rows = []
for (acc, reg, rule), g in core.groupby(["accession", "region", "rule"]):
    a, x = anchor.get(rule, set()), expected.get(rule, set())
    gk = [set(kos.get(p, [])) for p in g.protein_id]
    rows.append({
        "accession": acc, "region": reg, "rule": rule, "n_core": len(g),
        "n_core_with_ko": sum(1 for s in gk if s),
        "anchor_core": any(s & a for s in gk) if a else None,
        "anchor_region": bool(region_kos.get((acc, reg), set()) & a) if a else None,
        "frac_expected": sum(1 for s in gk if s & x) / len(g) if x else None,
        "core_kos": ";".join(sorted({k for s in gk for k in s})),
    })
R = pd.DataFrame(rows)
R["frac_with_ko"] = R.n_core_with_ko / R.n_core
R["state"] = [None if a is None else "supported" if a else "silent" if n == 0
              else "consistent" if f > 0 else "contradicted"
              for a, n, f in zip(R.anchor_core, R.n_core_with_ko, R.frac_expected)]
R.to_csv(derived("rcgc_kofam_support.csv"), index=False)
# keep lists for the sensitivity reruns (USAL_RCGC_KEEP, scripts/run_analyses.sh):
#   nocontra  every rCGC except those KOfam contradicts (uncurated and silent stay in)
#   anchor    only rCGCs whose core genes carry the anchor KO (the strictest reading)
for name, keep in [("nocontra", R.state != "contradicted"), ("anchor", R.state == "supported")]:
    R.loc[keep, ["accession", "region", "rule"]].to_csv(
        derived("rcgc_keep_%s.csv" % name), index=False)


def top(series, n=3):
    vc = series[series != ""].value_counts()
    tot = len(series)
    return "; ".join("%s (%d%%)" % (k, round(100 * v / tot)) for k, v in vc.head(n).items())


core["best_ko"] = core.protein_id.map(
    lambda p: "%s %s" % (best.ko[p], best.ko_definition[p].split(" [EC")[0][:45])
    if p in best.index else "")
summary = []
for rule, r in R.groupby("rule"):
    c = core[core.rule == rule]
    s = {"rule": rule, "n_rcgc": len(r), "n_core_genes": len(c),
         "pct_core_with_ko": 100 * r.n_core_with_ko.sum() / r.n_core.sum()}
    if rule in uncurated or not anchor.get(rule):
        s.update(pct_anchor_core=None, pct_anchor_region=None, median_frac_expected=None,
                 support="uncurated")
    else:
        pa = 100 * r.anchor_core.mean()
        s.update(pct_anchor_core=pa, pct_anchor_region=100 * r.anchor_region.mean(),
                 median_frac_expected=r.frac_expected.median(),
                 support="supported" if pa >= 80 else "partial" if pa >= 50 else "weak")
        for st in ["consistent", "contradicted", "silent"]:
            s["pct_" + st] = 100 * (r.state == st).mean()
    s["top_core_kos"] = top(c.best_ko)
    s["top_core_prokka_products"] = top(c["product"])
    summary.append(s)
RANK = {"weak": 0, "partial": 1, "uncurated": 2, "supported": 3}    # problems first
S = pd.DataFrame(summary)
S = S.assign(_r=S.support.map(RANK)).sort_values(["_r", "n_rcgc"], ascending=[True, False]) \
     .drop(columns="_r")
S.to_csv(derived("rule_kofam_support.csv"), index=False, float_format="%.1f")

print("\nrCGCs scored: %d (rule x region), %d rules" % (len(R), R.rule.nunique()))
cur = R[R.anchor_core.notna()]
print("anchor KO on a rule-core gene: %d of %d curated rCGCs (%.1f%%); anywhere in region %.1f%%"
      % (cur.anchor_core.sum(), len(cur), 100 * cur.anchor_core.mean(),
         100 * cur.anchor_region.mean()))
for k in ["supported", "partial", "weak", "uncurated"]:
    sub = S[S.support == k]
    print("  %-10s %2d rules, %4d rCGCs" % (k, len(sub), sub.n_rcgc.sum()))
print("per rCGC state: " + ", ".join("%s %d" % (k, v) for k, v in
                                    cur.state.value_counts().items()))
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 70)
print("\nper rule (support = share of rCGCs whose required genes carry the anchor KO):")
print(S[["rule", "n_rcgc", "pct_anchor_core", "pct_consistent", "pct_contradicted",
         "pct_silent", "pct_anchor_region", "pct_core_with_ko", "support"]].to_string(index=False, float_format=lambda v: "%.0f" % v
                                                   if abs(v) >= 1.5 else "%.2f" % v))
print("\nwhat the core genes of partial/weak/uncurated rules are (best KO; Prokka product;"
      "\n  'instead' = KOs on the core genes of contradicted rCGCs, what KOfam says they are):")
for _, s in S[S.support.isin(["partial", "weak", "uncurated"])].iterrows():
    cr = R[(R.rule == s.rule) & (R.state == "contradicted")].core_kos
    ck = pd.Series([k for v in cr for k in v.split(";") if k]).value_counts().head(4)
    kd = H.drop_duplicates("ko").set_index("ko").ko_definition
    instead = "; ".join("%s %s x%d" % (k, kd[k].split(" [EC")[0][:40], v) for k, v in ck.items())
    print("  %s [%s, n=%d]\n     KO:     %s\n     Prokka: %s%s"
          % (s.rule, s.support, s.n_rcgc, s.top_core_kos, s.top_core_prokka_products,
             "\n     instead (%d contradicted): %s" % (len(cr), instead) if len(cr) else ""))
print("\nwrote derived/rcgc_kofam_support.csv, derived/rule_kofam_support.csv,"
      " rcgc_keep_nocontra.csv (%d), rcgc_keep_anchor.csv (%d)"
      % ((R.state != "contradicted").sum(), (R.state == "supported").sum()))
