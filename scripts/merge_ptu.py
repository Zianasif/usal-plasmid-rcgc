import openpyxl, csv, collections

RS   = "/home/zian/usal-plasmids/raw/redondo_salvo/SuppData_5.xlsx"
BASE = "/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis/"
MT   = BASE + "derived/plasmid_master_table.csv"

wb = openpyxl.load_workbook(RS, read_only=True, data_only=True)
ws = wb.worksheets[0]; rows = list(ws.iter_rows(values_only=True)); wb.close()

# footnotes live in column E of the first few rows
print("--- footnotes from Supplementary Data 2 ---")
for r in rows[:8]:
    if len(r) > 4 and r[4]: print("   ", str(r[4]))

ptu = {}
for r in rows[2:]:
    if not r or r[0] is None: continue
    acc = str(r[0]).strip()
    ptu[acc] = {
        "ptu":  "" if r[1] in (None, "-") else str(r[1]).strip(),
        "hr":   "" if r[2] in (None, "-") else str(r[2]).strip(),
        "filt": "" if r[3] is None else str(r[3]).strip(),
    }
print("\nRedondo-Salvo rows:", len(ptu))
print("  Filtered flag:", dict(collections.Counter(v["filt"] for v in ptu.values())))
print("  with PTU label:", sum(1 for v in ptu.values() if v["ptu"]))

with open(MT) as fh:
    rd = list(csv.reader(fh)); hdr, data = rd[0], rd[1:]
i = {c: n for n, c in enumerate(hdr)}

acc_ours = [r[i["accession"]] for r in data]
have = sum(1 for a in acc_ours if a in ptu)
print("\n--- coverage against our 9,183 ---")
print("  found in Redondo-Salvo table :", have)
print("  NOT found                    :", len(acc_ours) - have)
labelled = sum(1 for a in acc_ours if ptu.get(a, {}).get("ptu"))
print("  of ours, carry a PTU label   : %d (%.1f%%)" % (labelled, 100*labelled/len(acc_ours)))

# agreement with the PTU values Zaki already had in S2
agree = dis = onlyrs = onlys2 = 0
for r in data:
    a, mine = r[i["accession"]], r[i["ptu"]]
    theirs = ptu.get(a, {}).get("ptu", "")
    if mine and theirs:
        if mine == theirs: agree += 1
        else: dis += 1
    elif theirs and not mine: onlyrs += 1
    elif mine and not theirs: onlys2 += 1
print("\n--- cross-check vs File S2's PTU column ---")
print("  agree:", agree, " disagree:", dis, " only in Redondo-Salvo:", onlyrs, " only in S2:", onlys2)

# write enriched table
hdr2 = hdr + ["ptu_rs","host_range_rs","rs_filtered"]
out = BASE + "derived/plasmid_master_table_ptu.csv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(hdr2)
    for r in data:
        p = ptu.get(r[i["accession"]], {})
        w.writerow(r + [p.get("ptu",""), p.get("hr",""), p.get("filt","")])
print("\nwrote", out)

# host-range distribution now available for the whole set
print("\n--- host range across all 9,183 (Redondo-Salvo coding) ---")
for k, v in collections.Counter(ptu.get(a, {}).get("hr","") or "(none)" for a in acc_ours).most_common():
    print("   %-10s %5d" % (k, v))

# PTU coverage by order - what we can now stratify
by = collections.defaultdict(lambda: [0,0])
for r in data:
    o = r[i["order"]] or "(unassigned)"
    by[o][0] += 1
    if ptu.get(r[i["accession"]], {}).get("ptu"): by[o][1] += 1
print("\n%-22s %6s %8s %8s" % ("ORDER","n","w/PTU","%"))
for o, (n, p) in sorted(by.items(), key=lambda kv: -kv[1][0])[:15]:
    print("%-22s %6d %8d %7.1f%%" % (o, n, p, 100*p/n))
