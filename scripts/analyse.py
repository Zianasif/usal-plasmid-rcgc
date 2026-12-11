"""Full-dataset rCGC analysis: size-banded rates, negative binomial models, PTU mobility."""
import json, os, csv, math
import numpy as np, pandas as pd, statsmodels.api as sm

from usal_paths import RHIZO1 as WORK, derived, rcgc_keep
MT   = derived("plasmid_master_table_ptu.csv")
KEEP = rcgc_keep()   # None = count every rCGC (the default); else the KOfam-filtered set

meta = pd.read_csv(MT)
# host range: clean Arabic strays (4->IV, 6->VI) noted in Redondo-Salvo Supp Data 2
meta["host_range_rs"] = meta["host_range_rs"].fillna("").astype(str).replace(
    {"4": "IV", "6": "VI", "nan": ""})

rec = []
for acc in meta["accession"]:
    js = os.path.join(WORK, acc, acc + ".json")
    if not os.path.isfile(js):
        rec.append((acc, np.nan, np.nan, "")); continue
    d = json.load(open(js))
    n, core, prods = 0, 0, []
    for r in d.get("records", []):
        for i, a in enumerate(r.get("areas", []), 1):     # i = the regionNNN of the GBK
            kept = [p for p in a.get("products") or []
                    if KEEP is None or (acc, i, p) in KEEP]
            if not kept:
                continue
            n += 1
            prods.extend(kept)
            for pc in a.get("protoclusters", {}).values():
                if pc["product"] in kept:
                    core += pc["core_end"] - pc["core_start"]
    rec.append((acc, n, core, ";".join(sorted(set(prods)))))

r = pd.DataFrame(rec, columns=["accession", "n_rcgc", "rcgc_core_bp", "rcgc_rules"])
df = meta.merge(r, on="accession")
df["mb"] = df["size_bp"] / 1e6

print("=== coverage ===")
if KEEP is not None:
    print("  rCGC filter (USAL_RCGC_KEEP): %d rule calls kept" % len(KEEP))
print("  plasmids in dataset      :", len(df))
print("  scored                   :", int(df["n_rcgc"].notna().sum()))
print("  not scored (too short)   :", int(df["n_rcgc"].isna().sum()),
      list(df.loc[df["n_rcgc"].isna(), "size_bp"]))
d = df[df["n_rcgc"].notna()].copy()
d["n_rcgc"] = d["n_rcgc"].astype(int)
print("  total rCGCs              :", int(d["n_rcgc"].sum()))
print("  total BGCs (2023)        :", int(d["n_bgc"].sum()))
print("  plasmids with >=1 rCGC   : %d (%.1f%%)" % ((d.n_rcgc > 0).sum(), 100*(d.n_rcgc > 0).mean()))
print("  plasmids with >=1 BGC    : %d (%.1f%%)" % ((d.n_bgc > 0).sum(), 100*(d.n_bgc > 0).mean()))
print("  overall rCGC/Mb %.3f   BGC/Mb %.3f" % (d.n_rcgc.sum()/d.mb.sum(), d.n_bgc.sum()/d.mb.sum()))

d.to_csv(derived("rcgc_counts_full.csv"), index=False)

print("\n=== 1. size floor, whole dataset ===")
bands = [(0,10e3,"<10kb"),(10e3,50e3,"10-50kb"),(50e3,200e3,"50-200kb"),
         (200e3,1e6,"200kb-1Mb"),(1e6,1e12,">1Mb")]
print("%-12s %6s %9s %8s %8s %9s %9s" % ("band","n","Mb","rCGC","BGC","rCGC/Mb","BGC/Mb"))
for lo,hi,lab in bands:
    s = d[(d.size_bp>=lo)&(d.size_bp<hi)]
    if not len(s): continue
    print("%-12s %6d %9.1f %8d %8d %9.2f %9.2f"
          % (lab,len(s),s.mb.sum(),s.n_rcgc.sum(),s.n_bgc.sum(),
             s.n_rcgc.sum()/s.mb.sum(), s.n_bgc.sum()/s.mb.sum()))

print("\n=== 2. independence, whole dataset (>=50kb, n=%d) ==="
      % len(d[d.size_bp>=50e3]))
big = d[d.size_bp>=50e3]
print("  r(size, rCGC)      = %+.3f" % big.size_bp.corr(big.n_rcgc))
print("  r(size, BGC)       = %+.3f" % big.size_bp.corr(big.n_bgc))
print("  r(rCGC, BGC)       = %+.3f" % big.n_rcgc.corr(big.n_bgc))
print("  r(rCGC/Mb, BGC/Mb) = %+.3f  <- size removed"
      % (big.n_rcgc/big.mb).corr(big.n_bgc/big.mb))
print("  Spearman(rCGC/Mb, BGC/Mb) = %+.3f"
      % (big.n_rcgc/big.mb).corr(big.n_bgc/big.mb, method="spearman"))

print("\n=== 3. per-order rates, within size bands (>=50kb only) ===")
keep = big.groupby("order").filter(lambda g: len(g) >= 40)
print("%-20s %5s %8s %6s %9s %9s" % ("order","n","Mb","rCGC","rCGC/Mb","BGC/Mb"))
for o, g in sorted(keep.groupby("order"), key=lambda kv: -kv[1].n_rcgc.sum()/kv[1].mb.sum()):
    print("%-20s %5d %8.1f %6d %9.2f %9.2f"
          % (o[:20], len(g), g.mb.sum(), g.n_rcgc.sum(),
             g.n_rcgc.sum()/g.mb.sum(), g.n_bgc.sum()/g.mb.sum()))

def _exp(v):
    """exp() for printing: an order with no rCGCs (separation) has a coefficient near -inf
    and a huge SE, so exp(b + 1.96 se) overflows. Before 2026-12-09 that crashed the script
    here, after rcgc_counts_full.csv was written; the superseded NB section never printed.
    The order models are in order_models_clustered.py, which drops such orders."""
    return math.exp(v) if v < 700 else float("inf")


def nb(data, formula_cols, ref=None, label=""):
    """Negative binomial, log(Mb) offset -> coefficients are log rate ratios per Mb."""
    y = data["n_rcgc"].values.astype(float)
    X = pd.get_dummies(data[formula_cols[0]].astype(str), drop_first=False, dtype=float)
    if ref and ref in X.columns: X = X.drop(columns=[ref])
    X = sm.add_constant(X)
    off = np.log(data["mb"].values)
    try:
        m = sm.NegativeBinomial(y, X.values, offset=off).fit(disp=0, maxiter=200)
    except Exception as e:
        print("   model failed:", e); return
    names = list(X.columns)
    print("\n%s  (NB, offset=log Mb, reference = %s, n=%d)" % (label, ref, len(data)))
    print("   %-24s %8s %8s %10s" % ("term","RR","p","95% CI"))
    for i, nm in enumerate(names):
        if nm == "const": continue
        b, se = m.params[i], m.bse[i]
        p = m.pvalues[i]
        print("   %-24s %8.2f %8.3g   %.2f-%.2f"
              % (nm[:24], _exp(b), p, _exp(b-1.96*se), _exp(b+1.96*se)))
    print("   alpha (overdispersion) = %.3f" % m.params[-1])

print("\n=== 4. order effects adjusted for size (NB regression) ===")
nb(keep, ["order"], ref="Rhizobiales", label="rCGC ~ order")

print("\n=== 5. THE MOBILITY QUESTION: rCGC vs PTU host-range grade ===")
print("    NAIVE: every plasmid counted as independent. Plasmids of one PTU are near-copies,")
print("    so these p-values are far too small. analyse4.py clusters on PTU and the trend")
print("    does not survive: docs/FINDINGS.md, 'mobility thesis not answerable'.")
hr = big[big.host_range_rs.isin(["I","II","III","IV","V","VI"])].copy()
print("%-6s %6s %8s %7s %9s %9s %10s" % ("grade","n","Mb","rCGC","rCGC/Mb","BGC/Mb","%w/rCGC"))
order_g = ["I","II","III","IV","V","VI"]
for g in order_g:
    s = hr[hr.host_range_rs==g]
    if not len(s): continue
    print("%-6s %6d %8.1f %7d %9.2f %9.2f %9.1f%%"
          % (g,len(s),s.mb.sum(),s.n_rcgc.sum(),s.n_rcgc.sum()/s.mb.sum(),
             s.n_bgc.sum()/s.mb.sum(),100*(s.n_rcgc>0).mean()))
nb(hr, ["host_range_rs"], ref="I", label="rCGC ~ host range grade")

# ordinal trend: grade as numeric
hr["grade_num"] = hr.host_range_rs.map({g:i+1 for i,g in enumerate(order_g)})
y = hr.n_rcgc.values.astype(float)
X = sm.add_constant(hr[["grade_num"]].values.astype(float))
m = sm.NegativeBinomial(y, X, offset=np.log(hr.mb.values)).fit(disp=0, maxiter=200)
print("\n   ordinal trend across grades I->VI:")
print("   RR per grade step = %.3f   p = %.3g   95%% CI %.3f-%.3f"
      % (math.exp(m.params[1]), m.pvalues[1],
         math.exp(m.params[1]-1.96*m.bse[1]), math.exp(m.params[1]+1.96*m.bse[1])))
