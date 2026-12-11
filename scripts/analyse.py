"""Full-dataset rCGC analysis: counts per plasmid (writes rcgc_counts_full.csv), size-banded
rates, negative binomial models, PTU mobility; then follow-up reports A-C (at the end).
The clustered order models that replace sections 4 and A are in order_models_clustered.py."""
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
print("    so these p-values are far too small. Follow-up C clusters on PTU and the trend")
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


# ======================================================================================
# Follow-up reports A-C. Until 2026-12-11 these were analyse2.py, analyse3.py and
# analyse4.py, run after this script on the table it writes. Each is one function, its
# code unchanged, and reads rcgc_counts_full.csv back from disk as before.
# ======================================================================================

def followup_independence():
    """A. independence within order; catabolic vs biosynthetic; host range (was analyse2.py)."""
    d = pd.read_csv(derived("rcgc_counts_full.csv"))
    d = d[d.n_rcgc.notna()].copy()
    d["n_rcgc"] = d.n_rcgc.astype(int)
    d["mb"] = d.size_bp / 1e6
    big = d[d.size_bp >= 50e3].copy()

    def safe_exp(x):
        try: return math.exp(x)
        except OverflowError: return float("inf")

    def nb(data, col, ref, label):
        data = data.copy()
        # drop levels with zero outcome: perfectly separated, report separately
        tot = data.groupby(col).n_rcgc.sum()
        zero = sorted(tot[tot == 0].index.tolist())
        data = data[~data[col].isin(zero)]
        y = data.n_rcgc.values.astype(float)
        X = pd.get_dummies(data[col].astype(str), dtype=float)
        if ref in X.columns: X = X.drop(columns=[ref])
        X = sm.add_constant(X)
        m = sm.NegativeBinomial(y, X.values, offset=np.log(data.mb.values)).fit(disp=0, maxiter=300)
        print("\n%s  (NB, offset=log Mb, ref=%s, n=%d)" % (label, ref, len(data)))
        print("   %-22s %7s %10s %14s" % ("term", "RR", "p", "95% CI"))
        for i, nm in enumerate(X.columns):
            if nm == "const": continue
            b, se, p = m.params[i], m.bse[i], m.pvalues[i]
            print("   %-22s %7.2f %10.3g   %.2f-%.2f"
                  % (nm[:22], safe_exp(b), p, safe_exp(b-1.96*se), safe_exp(b+1.96*se)))
        if zero:
            print("   excluded (zero rCGCs observed): %s" % ", ".join(zero))
        print("   alpha = %.3f" % m.params[-1])
        return m

    print("=== A. independence, done honestly ===")
    print("Across the whole dataset, orders differ in BOTH rates, so taxonomy induces")
    print("correlation. The independence test has to be WITHIN order.\n")
    print("  pooled (>=50kb): Pearson r(rCGC/Mb, BGC/Mb) = %+.3f  Spearman = %+.3f"
          % ((big.n_rcgc/big.mb).corr(big.n_bgc/big.mb),
             (big.n_rcgc/big.mb).corr(big.n_bgc/big.mb, method="spearman")))
    # within-order: residualise both rates on order, then correlate
    g = big.groupby("order")
    rr = (big.n_rcgc/big.mb); bb = (big.n_bgc/big.mb)
    rr_res = rr - g[["n_rcgc"]].transform("sum").n_rcgc/g[["mb"]].transform("sum").mb
    bb_res = bb - g[["n_bgc"]].transform("sum").n_bgc/g[["mb"]].transform("sum").mb
    print("  within-order (order mean removed): Pearson = %+.3f  Spearman = %+.3f"
          % (rr_res.corr(bb_res), rr_res.corr(bb_res, method="spearman")))
    print("\n  per-order Pearson r(rCGC/Mb, BGC/Mb), orders with n>=80:")
    for o, s in big.groupby("order"):
        if len(s) < 80: continue
        print("     %-20s n=%4d  r = %+.3f" % (o[:20], len(s), (s.n_rcgc/s.mb).corr(s.n_bgc/s.mb)))

    print("\n=== B. the catabolic-vs-biosynthetic axis ===")
    print("ratio of rCGC/Mb to BGC/Mb per order (>=50kb, n>=40)")
    print("   %-20s %5s %8s %9s %9s %8s" % ("order","n","Mb","rCGC/Mb","BGC/Mb","ratio"))
    rows=[]
    for o, s in big.groupby("order"):
        if len(s) < 40: continue
        r_, b_ = s.n_rcgc.sum()/s.mb.sum(), s.n_bgc.sum()/s.mb.sum()
        rows.append((o, len(s), s.mb.sum(), r_, b_, (r_/b_) if b_ else float("inf")))
    for o,n,mb,r_,b_,ra in sorted(rows, key=lambda t:-t[5]):
        print("   %-20s %5d %8.1f %9.2f %9.2f %8s"
              % (o[:20],n,mb,r_,b_, "inf" if ra==float("inf") else "%.2f"%ra))

    nb(big.groupby("order").filter(lambda g: len(g)>=40), "order", "Rhizobiales", "C. rCGC ~ order")

    print("\n=== D. THE MOBILITY QUESTION: rCGC vs PTU host-range grade ===")
    hr = big[big.host_range_rs.isin(["I","II","III","IV","V","VI"])].copy()
    print("   %-6s %6s %8s %7s %9s %9s %9s" % ("grade","n","Mb","rCGC","rCGC/Mb","BGC/Mb","%w/rCGC"))
    for gr in ["I","II","III","IV","V","VI"]:
        s = hr[hr.host_range_rs==gr]
        if not len(s): continue
        print("   %-6s %6d %8.1f %7d %9.2f %9.2f %8.1f%%"
              % (gr,len(s),s.mb.sum(),s.n_rcgc.sum(),s.n_rcgc.sum()/s.mb.sum(),
                 s.n_bgc.sum()/s.mb.sum(),100*(s.n_rcgc>0).mean()))
    nb(hr, "host_range_rs", "I", "   rCGC ~ host range grade")

    gmap={g:i+1 for i,g in enumerate(["I","II","III","IV","V","VI"])}
    hr["gn"]=hr.host_range_rs.map(gmap)
    for lab, sub in [("all orders", hr), ("excluding Rhizobiales", hr[hr.order!="Rhizobiales"])]:
        if sub.n_rcgc.sum()==0: continue
        X=sm.add_constant(sub[["gn"]].values.astype(float))
        m=sm.NegativeBinomial(sub.n_rcgc.values.astype(float),X,offset=np.log(sub.mb.values)).fit(disp=0,maxiter=300)
        print("   ordinal trend I->VI, %-22s RR/step = %.3f  p = %.3g  CI %.3f-%.3f  (n=%d)"
              %(lab, safe_exp(m.params[1]), m.pvalues[1],
                safe_exp(m.params[1]-1.96*m.bse[1]), safe_exp(m.params[1]+1.96*m.bse[1]), len(sub)))

def followup_host_range():
    """B. host range vs plasmid size; independence in order x size strata (was analyse3.py)."""
    d = pd.read_csv(derived("rcgc_counts_full.csv"))
    d = d[d.n_rcgc.notna()].copy(); d["n_rcgc"]=d.n_rcgc.astype(int); d["mb"]=d.size_bp/1e6
    big = d[d.size_bp>=50e3].copy()
    GR=["I","II","III","IV","V","VI"]
    hr = big[big.host_range_rs.isin(GR)].copy()

    print("=== 1. is the host-range trend just plasmid size again? ===")
    print("mean plasmid size by grade:")
    for g in GR:
        s=hr[hr.host_range_rs==g]
        if len(s): print("   grade %-3s n=%4d  mean %7.0f kb  median %7.0f kb"
                         %(g,len(s),s.size_bp.mean()/1e3,s.size_bp.median()/1e3))

    print("\nrCGC/Mb by grade WITHIN size band (the honest test):")
    bands=[(50e3,200e3,"50-200kb"),(200e3,1e6,"200kb-1Mb"),(1e6,1e12,">1Mb")]
    hdr="   %-12s"%"band"+"".join("%12s"%("grade "+g) for g in GR); print(hdr)
    for lo,hi,lab in bands:
        cells=[]
        for g in GR:
            s=hr[(hr.host_range_rs==g)&(hr.size_bp>=lo)&(hr.size_bp<hi)]
            cells.append("  n=%d %.2f"%(len(s),s.n_rcgc.sum()/s.mb.sum()) if len(s) else "          -")
        print("   %-12s"%lab+"".join("%12s"%c for c in cells))

    print("\n=== 2. models with log(size) as a FREE covariate, not a fixed offset ===")
    print("(rCGC/Mb rises super-linearly with size, so a log-Mb offset under-corrects)")
    hr2=hr.copy(); hr2["lsz"]=np.log(hr2.mb)
    X=pd.get_dummies(hr2.host_range_rs.astype(str),dtype=float).drop(columns=["I"])
    X["log_mb"]=hr2.lsz.values; X=sm.add_constant(X)
    m=sm.NegativeBinomial(hr2.n_rcgc.values.astype(float),X.values).fit(disp=0,maxiter=400)
    def sx(v):
        try: return math.exp(v)
        except OverflowError: return float("inf")
    print("   %-14s %7s %10s %14s"%("term","RR","p","95% CI"))
    for i,nm in enumerate(X.columns):
        if nm=="const": continue
        b,se,p=m.params[i],m.bse[i],m.pvalues[i]
        print("   %-14s %7.2f %10.3g   %.2f-%.2f"%(nm[:14],sx(b),p,sx(b-1.96*se),sx(b+1.96*se)))

    print("\n=== 3. presence/absence (logistic) - robust to zero inflation ===")
    y=(hr2.n_rcgc>0).astype(float).values
    L=sm.Logit(y,X.values).fit(disp=0,maxiter=400)
    print("   %-14s %7s %10s %14s"%("term","OR","p","95% CI"))
    for i,nm in enumerate(X.columns):
        if nm=="const": continue
        b,se,p=L.params[i],L.bse[i],L.pvalues[i]
        print("   %-14s %7.2f %10.3g   %.2f-%.2f"%(nm[:14],sx(b),p,sx(b-1.96*se),sx(b+1.96*se)))

    print("\n=== 4. what are the 28 grade-VI plasmids? ===")
    v6=hr[hr.host_range_rs=="VI"]
    print("   n=%d, %.1f Mb, %d rCGCs, %d with >=1"%(len(v6),v6.mb.sum(),v6.n_rcgc.sum(),(v6.n_rcgc>0).sum()))
    print(v6.groupby("order").agg(n=("accession","size"),mb=("mb","sum"),rcgc=("n_rcgc","sum")).to_string())
    print("   PTUs:", ", ".join(sorted(set(v6.ptu_rs.dropna().astype(str)))[:12]))

    print("\n=== 5. independence within order AND size band ===")
    rows=[]
    for (o,b),s in big.assign(band=pd.cut(big.size_bp,[50e3,200e3,1e6,1e12],
            labels=["50-200kb","200kb-1Mb",">1Mb"])).groupby(["order","band"],observed=True):
        if len(s)<40: continue
        rr=(s.n_rcgc/s.mb); bb=(s.n_bgc/s.mb)
        rows.append((o,b,len(s),rr.corr(bb),rr.corr(bb,method="spearman")))
    print("   %-20s %-11s %5s %9s %10s"%("order","band","n","Pearson","Spearman"))
    for o,b,n,p_,s_ in sorted(rows,key=lambda t:-t[2]):
        print("   %-20s %-11s %5d %+9.3f %+10.3f"%(o[:20],b,n,p_,s_))
    pe=[r[3] for r in rows if not np.isnan(r[3])]; sp=[r[4] for r in rows if not np.isnan(r[4])]
    print("   median across strata: Pearson %+.3f   Spearman %+.3f"%(np.median(pe),np.median(sp)))

def followup_ptu():
    """C. PTU pseudo-replication: the host-range trend, clustered on PTU (was analyse4.py)."""
    d=pd.read_csv(derived("rcgc_counts_full.csv"))
    d=d[d.n_rcgc.notna()].copy(); d["n_rcgc"]=d.n_rcgc.astype(int); d["mb"]=d.size_bp/1e6
    big=d[d.size_bp>=50e3].copy(); GR=["I","II","III","IV","V","VI"]
    hr=big[big.host_range_rs.isin(GR)].copy()

    print("=== pseudo-replication: how clustered are plasmids within PTUs? ===")
    pc=hr.groupby("ptu_rs").size().sort_values(ascending=False)
    print("   PTUs represented: %d across %d plasmids"%(len(pc),len(hr)))
    print("   largest PTUs:", ", ".join("%s(n=%d)"%(k,v) for k,v in pc.head(6).items()))
    print("   plasmids in PTUs of size>=10: %d (%.0f%%)"
          %(hr.groupby('ptu_rs').filter(lambda g:len(g)>=10).shape[0],
            100*hr.groupby('ptu_rs').filter(lambda g:len(g)>=10).shape[0]/len(hr)))

    print("\n=== host-range trend, COLLAPSED TO ONE ROW PER PTU ===")
    print("   (each PTU contributes once: summed rCGCs over summed Mb)")
    ptu=hr.groupby(["ptu_rs","host_range_rs"]).agg(
        n_plasmid=("accession","size"),mb=("mb","sum"),
        rcgc=("n_rcgc","sum"),bgc=("n_bgc","sum")).reset_index()
    print("   %-6s %7s %9s %8s %9s %9s %10s"%("grade","nPTU","nPlasmid","Mb","rCGC","rCGC/Mb","%PTU w/rCGC"))
    for g in GR:
        s=ptu[ptu.host_range_rs==g]
        if not len(s): continue
        print("   %-6s %7d %9d %8.1f %9d %9.2f %9.1f%%"
              %(g,len(s),s.n_plasmid.sum(),s.mb.sum(),s.rcgc.sum(),
                s.rcgc.sum()/s.mb.sum(),100*(s.rcgc>0).mean()))

    print("\n=== grade VI without PTU-P1 (the 20 near-identical Burkholderiales) ===")
    v6=hr[hr.host_range_rs=="VI"]
    for p,s in v6.groupby("ptu_rs"):
        print("   %-12s n=%2d  %.2f Mb  rCGC=%d  rate=%.2f/Mb"
              %(p,len(s),s.mb.sum(),s.n_rcgc.sum(),s.n_rcgc.sum()/s.mb.sum()))
    print("   -> grade VI rests on ONE PTU. As independent evidence: n=1, not 28.")

    print("\n=== cluster-robust test of the I/II vs III-V contrast ===")
    sub=hr[hr.host_range_rs.isin(GR)].copy()
    sub["narrow"]=sub.host_range_rs.isin(["I","II"]).astype(float)
    sub["lsz"]=np.log(sub.mb)
    X=sm.add_constant(pd.DataFrame({"narrow":sub.narrow.values,"log_mb":sub.lsz.values}))
    # Poisson with SEs clustered on PTU - robust to both overdispersion and PTU replication
    m=sm.GLM(sub.n_rcgc.values.astype(float),X.values,family=sm.families.Poisson()).fit(
        cov_type="cluster",cov_kwds={"groups":sub.ptu_rs.fillna("nan").astype(str).values})
    # fillna("nan"): the 18 graded plasmids with no PTU form one cluster. That is what
    # astype(str) did before pandas 3 (NaN -> "nan"), and what FINDINGS reports (p = 0.105,
    # CI 0.83-7.15). Pandas 3 keeps NaN, and the clustering then crashed. Treating each as its
    # own cluster, as order_models_clustered.py does, gives the same (p = 0.105, CI 0.83-7.14).
    for i,nm in enumerate(["const","narrow(I/II vs III-VI)","log_mb"]):
        if nm=="const": continue
        b,se,p=m.params[i],m.bse[i],m.pvalues[i]
        print("   %-24s RR=%6.2f  p=%-10.3g 95%% CI %.2f-%.2f"
              %(nm,math.exp(b),p,math.exp(b-1.96*se),math.exp(b+1.96*se)))
    print("   (Poisson, SEs clustered on PTU, n=%d plasmids in %d PTUs)"
          %(len(sub),sub.ptu_rs.nunique()))


for part in (followup_independence, followup_host_range, followup_ptu):
    print("\n\n######## %s ########" % part.__doc__)
    part()
