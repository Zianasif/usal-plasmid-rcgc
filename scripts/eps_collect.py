"""Collect epsSMASH results (phase 2, Q7) into derived tables.

Reads work/epssmash/<ACC>/<ACC>.json (scripts/run_smash_one.sh eps: Prokka gene calls,
--minimal, strictness "loose") and the rule files of the installed epsSMASH, which say
which tier each rule belongs to. Writes, under derived/eps/:

  eps_protoclusters.csv  one row per rule hit: accession, region, rule, category, tier,
                         core and protocluster coordinates
  eps_counts.csv         one row per plasmid: the master-table metadata, plus EPS region
                         counts at the three tiers and core bp

Tiers. epsSMASH reads strict.txt, then relaxed.txt, then loose.txt, and the run used all
three. No strict rule has a looser superior (checked 2026-12-11), so the strict hits of a
loose run are those of a strict run. Region counts per tier are rebuilt here by merging the
protocluster extents of that tier or stricter, which is how antiSMASH forms regions; for
"loose" this must reproduce the number of areas in the JSON, and is asserted.
"""
import glob
import json
import os
import re
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from usal_paths import DATA, derived  # noqa: E402

EPS = os.environ.get("USAL_EPS") or os.path.join(DATA, "work/epssmash")
RULES = glob.glob("/home/zian/micromamba/envs/epssmash/lib/python3.*/site-packages/"
                  "epssmash/detection/custom_detection/cluster_rules")[0]
OUT = derived("eps")
os.makedirs(OUT, exist_ok=True)
RANK = {"strict": 0, "relaxed": 1, "loose": 2}

tier, cat = {}, {}
for t in RANK:
    cur = None
    for line in open(os.path.join(RULES, t + ".txt")):
        line = line.split("#")[0].rstrip()
        m = re.match(r"RULE\s+(\S+)", line)
        if m:
            cur = m.group(1)
            tier[cur] = t
            continue
        m = re.match(r"\s+CATEGORY\s+(\S+)", line)
        if m and cur:
            cat[cur] = m.group(1)
print("rules: %d (%s)" % (len(tier), ", ".join("%s %d" % (t, list(tier.values()).count(t)) for t in RANK)))


def merged_count(extents):
    """number of groups of overlapping [start, end) intervals"""
    n, end = 0, None
    for s, e in sorted(extents):
        if end is None or s >= end:
            n += 1
            end = e
        else:
            end = max(end, e)
    return n


meta = pd.read_csv(derived("plasmid_master_table_ptu.csv"))
pcs, rows, bad = [], [], []
for acc in meta.accession:
    js = os.path.join(EPS, acc, acc + ".json")
    if not os.path.isfile(js):
        rows.append({"accession": acc})
        continue
    j = json.load(open(js))
    n_areas, ext = 0, []
    for rec in j.get("records", []):
        for i, a in enumerate(rec.get("areas", []), 1):
            n_areas += 1
            for k, p in a["protoclusters"].items():
                rule = p["product"]
                assert rule in tier, rule
                pcs.append({"accession": acc, "region": i, "protocluster": int(k), "rule": rule,
                            "category": p["category"], "tier": tier[rule],
                            "pc_start": p["start"], "pc_end": p["end"],
                            "core_start": p["core_start"], "core_end": p["core_end"],
                            "core_bp": p["core_end"] - p["core_start"]})
                ext.append((RANK[tier[rule]], p["start"], p["end"], p["core_end"] - p["core_start"]))
    r = {"accession": acc}
    for t, rk in RANK.items():
        r["n_eps_" + t] = merged_count([(s, e) for k, s, e, _ in ext if k <= rk])
    r["eps_core_bp"] = sum(c for *_, c in ext)
    if r["n_eps_loose"] != n_areas:
        bad.append((acc, n_areas, r["n_eps_loose"]))
    rows.append(r)

P = pd.DataFrame(pcs, columns=["accession", "region", "protocluster", "rule", "category", "tier",
                               "pc_start", "pc_end", "core_start", "core_end", "core_bp"])
C = meta.merge(pd.DataFrame(rows), on="accession", how="left")
C["mb"] = C.size_bp / 1e6
P.to_csv(os.path.join(OUT, "eps_protoclusters.csv"), index=False)
C.to_csv(os.path.join(OUT, "eps_counts.csv"), index=False)

print("plasmids scored: %d of %d" % (C.n_eps_loose.notna().sum(), len(C)))
print("region count rebuilt from protoclusters != JSON areas: %d plasmids %s"
      % (len(bad), bad[:5]))
assert not bad
for t in RANK:
    s = C["n_eps_" + t]
    print("EPS regions, %-7s tier and stricter: %5d on %4d plasmids (%.2f%%), %.2f per Mb"
          % (t, s.sum(), (s > 0).sum(), 100 * (s > 0).sum() / s.notna().sum(),
             s.sum() / C.loc[s.notna(), "mb"].sum()))
print("rule hits: %d, of which strict %d, relaxed %d, loose %d"
      % (len(P), (P.tier == "strict").sum(), (P.tier == "relaxed").sum(), (P.tier == "loose").sum()))
print("wrote %s/eps_protoclusters.csv, eps_counts.csv" % OUT)
