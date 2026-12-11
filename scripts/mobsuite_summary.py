#!/usr/bin/env python3
"""Collect MOB-suite mob_typer results for every plasmid into one table (stage 4).

usage: mobsuite_summary.py            reads work/mobsuite/<ACC>/mobtyper_results.txt

Writes derived/mobsuite_typing.csv, one row per plasmid:
  predicted_mobility      conjugative | mobilizable | non-mobilizable
  rep_types, relaxase_types, mpf_type, orit_types
  primary_cluster_id, secondary_cluster_id   MOB-suite's plasmid clusters (Mash-based)
  mash_nearest_neighbor, mash_neighbor_distance
  predicted_host_range_overall_rank/_name
  n_mge                   IS/transposon hits in mge.txt

Two caveats, printed below with numbers:
* MOB-suite's reference database is itself built largely from RefSeq plasmids, so many of
  ours will find THEMSELVES as nearest neighbour (distance 0). The cluster IDs are still
  what we want: an assignment of each plasmid to a lineage, available for every plasmid,
  where Redondo-Salvo PTUs cover only 39%.
* "non-mobilizable" means no relaxase was found, not that the plasmid cannot move: it can
  still be mobilised in trans via an unrecognised oriT, or carried by transposition.
"""
import os

import pandas as pd

from usal_paths import DATA, derived

STORE = os.path.join(DATA, "work/mobsuite")
KEEP = ["predicted_mobility", "rep_type(s)", "relaxase_type(s)", "mpf_type", "orit_type(s)",
        "primary_cluster_id", "secondary_cluster_id", "mash_nearest_neighbor",
        "mash_neighbor_distance", "mash_neighbor_identification",
        "predicted_host_range_overall_rank", "predicted_host_range_overall_name"]

meta = pd.read_csv(derived("plasmid_master_table_ptu.csv"))
rows, missing = [], []
for acc in meta.accession:
    f = os.path.join(STORE, acc, "mobtyper_results.txt")
    if not os.path.isfile(f):
        missing.append(acc)
        continue
    t = pd.read_csv(f, sep="\t", dtype=str)
    if len(t) != 1:
        raise SystemExit("%s: expected 1 row in mobtyper_results.txt, got %d" % (acc, len(t)))
    r = t.iloc[0]
    absent = [c for c in KEEP if c not in t.columns]
    if absent:
        raise SystemExit("%s: mob_typer output lacks columns %s" % (acc, absent))
    out = {"accession": acc}
    out.update({c.replace("(s)", "s"): r[c] for c in KEEP})
    mge = os.path.join(STORE, acc, "mge.txt")
    out["n_mge"] = (max(0, sum(1 for _ in open(mge)) - 1)
                    if os.path.isfile(mge) and os.path.getsize(mge) else 0)
    rows.append(out)

T = pd.DataFrame(rows).replace({"-": None})
T["mash_neighbor_distance"] = pd.to_numeric(T.mash_neighbor_distance, errors="coerce")
T.to_csv(derived("mobsuite_typing.csv"), index=False)

M = meta.merge(T, on="accession", how="left")
print("plasmids typed: %d of %d (%d missing)" % (len(T), len(meta), len(missing)))
if missing:
    print("  missing (first 10):", ", ".join(missing[:10]))
print("\npredicted mobility:")
print(T.predicted_mobility.value_counts(dropna=False).to_string())
print("\nMOB primary clusters: %d distinct over %d plasmids; %d plasmids without a cluster"
      % (T.primary_cluster_id.nunique(), len(T), T.primary_cluster_id.isna().sum()))
sz = T.primary_cluster_id.value_counts()
print("  cluster sizes: median %d, max %d (%s); %d%% of plasmids sit in clusters of 10+"
      % (sz.median(), sz.max(), sz.index[0],
         100 * T.primary_cluster_id.map(sz).ge(10).mean()))
print("nearest neighbour at Mash distance 0 (likely the plasmid itself in the DB): %d%%"
      % (100 * (T.mash_neighbor_distance == 0).mean()))
pt = M[M.ptu_rs.notna() & M.primary_cluster_id.notna()]
if len(pt):
    # agreement of the two lineage labels where both exist: is each PTU inside one MOB cluster?
    pure = pt.groupby("ptu_rs").primary_cluster_id.nunique()
    print("PTU vs MOB cluster, %d plasmids with both: %d of %d PTUs fall in a single MOB cluster"
          % (len(pt), (pure == 1).sum(), len(pure)))
print("\nmobility by order (orders with >= 100 plasmids, %):")
big = M[M.order.map(M.order.value_counts()) >= 100]
print((pd.crosstab(big.order, big.predicted_mobility, normalize="index") * 100)
      .round(0).astype(int).to_string())
print("\nwrote derived/mobsuite_typing.csv")
