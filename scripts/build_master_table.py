import openpyxl, csv, os, collections

BASE = "/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis/"
OUT  = BASE + "derived/"
os.makedirs(OUT, exist_ok=True)

def sheet(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.worksheets[0]; rows = list(ws.iter_rows(values_only=True)); wb.close()
    return rows

r1 = sheet(BASE + "spectrum.01523-23-s0001.xlsx")
r2 = sheet(BASE + "spectrum.01523-23-s0002 (1).xlsx")

TYPES = ["Others","RiPPs","NRPS","PKS-NRP_Hybrids","PKSother","PKSI","Terpene","Saccharides"]

s2 = {}
for r in r2[2:]:
    if not r or r[0] is None: continue
    acc = str(r[0]).strip()
    s2[acc] = {
        "n_bgc": r[1] or 0,
        "types": {t: (r[2+i] or 0) for i, t in enumerate(TYPES)},
        "ptu": ("" if r[12] in (None, "-") else str(r[12]).strip()),
        "host_range": ("" if r[13] in (None, "-") else str(r[13]).strip()),
        "bgc_bp": r[15] or 0,
        "bgc_pct": r[16] or 0,
    }

hdr = ["accession","plasmid_name","size_bp","topology","superkingdom","phylum","class",
       "order","family","genus","species","n_bgc","ptu","host_range","bgc_bp","bgc_pct"] + TYPES
rows = []
for r in r1[2:]:
    if not r or r[0] is None: continue
    acc = str(r[0]).strip()
    m = s2.get(acc)
    rec = [acc, r[1], r[2], r[3], r[5], r[6], r[7], r[8], r[9], r[10], r[11],
           m["n_bgc"] if m else 0,
           m["ptu"] if m else "",
           m["host_range"] if m else "",
           m["bgc_bp"] if m else 0,
           m["bgc_pct"] if m else 0]
    rec += [m["types"][t] if m else 0 for t in TYPES]
    rows.append(rec)

path = OUT + "plasmid_master_table.csv"
with open(path, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(hdr); w.writerows(rows)
print("wrote", path, len(rows), "rows")

# ---- baseline rates per order: the denominators the rCGC comparison will need ----
i = {c: n for n, c in enumerate(hdr)}
by = collections.defaultdict(lambda: {"n":0,"mb":0.0,"bgc":0,"with":0,"ptu":0})
for r in rows:
    o = r[i["order"]] or "(unassigned)"
    d = by[o]
    d["n"]   += 1
    d["mb"]  += (r[i["size_bp"]] or 0)/1e6
    d["bgc"] += r[i["n_bgc"]]
    d["with"]+= 1 if r[i["n_bgc"]] else 0
    d["ptu"] += 1 if r[i["ptu"]] else 0

print("\n%-22s %6s %9s %6s %8s %9s %8s" % ("ORDER","n","Mb","BGCs","BGC/Mb","%plasmids","%w/PTU"))
print("-"*78)
for o, d in sorted(by.items(), key=lambda kv: -kv[1]["n"])[:20]:
    print("%-22s %6d %9.1f %6d %8.2f %8.1f%% %7.1f%%"
          % (o, d["n"], d["mb"], d["bgc"], d["bgc"]/d["mb"] if d["mb"] else 0,
             100*d["with"]/d["n"], 100*d["ptu"]/d["n"]))

tot_n  = sum(d["n"] for d in by.values())
tot_mb = sum(d["mb"] for d in by.values())
tot_b  = sum(d["bgc"] for d in by.values())
tot_p  = sum(d["ptu"] for d in by.values())
print("-"*78)
print("%-22s %6d %9.1f %6d %8.2f %8s %7.1f%%"
      % ("ALL", tot_n, tot_mb, tot_b, tot_b/tot_mb, "", 100*tot_p/tot_n))

with open(OUT + "baseline_rates_by_order.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["order","n_plasmids","total_mb","n_bgc","bgc_per_mb","pct_plasmids_with_bgc","pct_with_ptu"])
    for o, d in sorted(by.items(), key=lambda kv: -kv[1]["n"]):
        w.writerow([o, d["n"], round(d["mb"],3), d["bgc"],
                    round(d["bgc"]/d["mb"],4) if d["mb"] else 0,
                    round(100*d["with"]/d["n"],2), round(100*d["ptu"]/d["n"],2)])
print("\nwrote", OUT + "baseline_rates_by_order.csv")
