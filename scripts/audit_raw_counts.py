"""Audit 1: recount every headline number from the raw tool outputs, not the derived tables.

Written 2026-12-11 for the correctness check. It reads only:
  work/rhizo_prokka/<ACC>/<ACC>.json     rhizoSMASH run 2 (primary)
  work/rhizo/<ACC>/<ACC>.json            rhizoSMASH run 1
  work/mobsuite/<ACC>/mobtyper_results.txt
  derived/bgc_regions_2023.csv           (the 2023 BGC regions mapped to accessions)
  derived/plasmid_master_table_ptu.csv   (File S1/S2 metadata: size, n_bgc from S2)
and compares each count with what derived/run2/ and docs/FINDINGS.md report.
Any mismatch is printed as MISMATCH; a clean run prints only OK lines.
"""
import glob
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = "/home/zian/usal-plasmids/work"
D = lambda *p: os.path.join(REPO, "derived", *p)

bad = 0


def check(label, got, want):
    global bad
    ok = got == want
    bad += not ok
    print("%-9s %-62s got %-10s expected %s" % ("OK" if ok else "MISMATCH", label, got, want))


def count_areas(run_dir):
    n, scored = {}, 0
    for f in glob.glob(os.path.join(run_dir, "*", "*.json")):
        acc = os.path.basename(os.path.dirname(f))
        with open(f) as fh:
            j = json.load(fh)
        n[acc] = sum(len(r.get("areas", [])) for r in j.get("records", []))
        scored += 1
    return n, scored


meta = pd.read_csv(D("plasmid_master_table_ptu.csv"))
check("plasmids in master table", len(meta), 9183)
check("total Mb (1 decimal)", round(meta.size_bp.sum() / 1e6, 1), 917.4)

# --- rCGCs from raw JSON -----------------------------------------------------------
r2, s2 = count_areas(os.path.join(WORK, "rhizo_prokka"))
r1, s1 = count_areas(os.path.join(WORK, "rhizo"))
check("run 2: plasmids with a rhizoSMASH JSON", s2, 9168)
check("run 2: rCGC regions (sum of areas)", sum(r2.values()), 1507)
check("run 1: plasmids with a rhizoSMASH JSON", s1, 9180)
check("run 1: rCGC regions", sum(r1.values()), 1506)

c2 = pd.read_csv(D("run2", "rcgc_counts_full.csv"))
m = c2.set_index("accession").n_rcgc.dropna().astype(int)
diff = [a for a in m.index if r2.get(a, 0) != m[a]]
check("run 2: per-plasmid rCGC count, derived vs raw (plasmids differing)", len(diff), 0)
print("          run 2 plasmids with >=1 rCGC: %d (%.1f%%)"
      % ((pd.Series(r2) > 0).sum(), 100 * (pd.Series(r2) > 0).sum() / 9183))

# --- BGCs ---------------------------------------------------------------------------
bgc = pd.read_csv(D("bgc_regions_2023.csv"))
check("2023 BGC regions mapped to accessions", len(bgc), 1560)
check("2023 BGC regions with no accession", int(bgc.accession.isna().sum()), 0)
per = bgc.groupby("accession").size()
s2n = meta.set_index("accession").n_bgc
d_ = [(a, per.get(a, 0), s2n[a]) for a in s2n.index if per.get(a, 0) != s2n[a]]
check("per-plasmid BGC count, region files vs File S2 (plasmids differing)", len(d_), 0)
check("plasmids carrying >=1 BGC", int((s2n > 0).sum()), 1029)

# --- MOB-suite from raw mob_typer files -------------------------------------------------
rows = []
for f in glob.glob(os.path.join(WORK, "mobsuite", "*", "mobtyper_results.txt")):
    t = pd.read_csv(f, sep="\t", dtype=str)
    rows.append(t)
mob = pd.concat(rows, ignore_index=True)
check("MOB-suite: plasmids typed (raw files)", mob.sample_id.nunique(), 9183)
vc = mob.groupby("sample_id").predicted_mobility.first().value_counts().to_dict()
check("MOB-suite: conjugative", vc.get("conjugative"), 2273)
check("MOB-suite: mobilizable", vc.get("mobilizable"), 2558)
check("MOB-suite: non-mobilizable", vc.get("non-mobilizable"), 4352)
dm = pd.read_csv(D("mobsuite_typing.csv")).set_index("accession").predicted_mobility
rawm = mob.groupby("sample_id").predicted_mobility.first()
check("MOB-suite: derived table vs raw files (plasmids differing)",
      int((dm.reindex(rawm.index) != rawm).sum()), 0)

# rCGCs on transferable plasmids (FINDINGS 10: 802 of 1,507, 53%)
mm = pd.Series(r2).rename("n").to_frame().join(rawm.rename("mob"))
on_mobile = int(mm.loc[mm.mob.isin(["conjugative", "mobilizable"]), "n"].sum())
check("rCGCs on conjugative or mobilizable plasmids", on_mobile, 802)
bm = per.rename("n").to_frame().join(rawm.rename("mob"))
print("          BGCs on transferable plasmids: %.0f%% (FINDINGS 10 says 58%%)"
      % (100 * bm.loc[bm.mob.isin(["conjugative", "mobilizable"]), "n"].sum() / bm.n.sum()))

# --- size floor (FINDINGS 3, on run 2) -------------------------------------------------
meta["n2"] = meta.accession.map(r2).fillna(0)
check("rCGCs on plasmids < 10 kb (run 2)", int(meta.loc[meta.size_bp < 10e3, "n2"].sum()), 0)

print("\n%d mismatches" % bad)
