import os, glob, collections, openpyxl

FA = "/home/zian/usal-plasmids/raw/extracted/fasta_final_filtered"
base = "/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis/"

wb = openpyxl.load_workbook(base + "spectrum.01523-23-s0001.xlsx", read_only=True, data_only=True)
ws = wb.worksheets[0]; rows = list(ws.iter_rows(values_only=True)); wb.close()
s1 = {str(r[0]).strip(): {"size": r[2], "topo": r[3], "phylum": r[6],
                          "order": r[8], "genus": r[10], "species": r[11]}
      for r in rows[2:] if r and r[0] is not None}

files = sorted(glob.glob(os.path.join(FA, "*.fasta")))
acc_f = {os.path.basename(p)[:-6] for p in files}
print("fasta files        :", len(files))
print("S1 accessions      :", len(s1))
print("in fasta not in S1 :", len(acc_f - set(s1)), sorted(acc_f - set(s1))[:5])
print("in S1 not in fasta :", len(set(s1) - acc_f), sorted(set(s1) - acc_f)[:5])

# measure real sequence lengths and compare to the table
bad, nrec, multi = [], 0, []
lengths = {}
for p in files:
    acc = os.path.basename(p)[:-6]
    n, L, hdrs = 0, 0, []
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"): n += 1; hdrs.append(line.strip())
            else: L += len(line.strip())
    nrec += n
    if n != 1: multi.append((acc, n))
    lengths[acc] = L
    want = s1.get(acc, {}).get("size")
    if isinstance(want, (int, float)) and L != want:
        bad.append((acc, L, int(want)))

print("\ntotal records      :", nrec)
print("files != 1 record  :", len(multi), multi[:5])
print("total bases        : %.1f Mb" % (sum(lengths.values())/1e6))
print("length mismatches vs S1:", len(bad))
for acc, got, want in bad[:10]:
    print("   %-16s fasta=%-9d S1=%-9d diff=%+d" % (acc, got, want, got-want))

ns = sum(1 for p in files[:0])
print("\n--- size range of the actual FASTA ---")
v = sorted(lengths.values())
print("  min=%d  median=%d  max=%d" % (v[0], v[len(v)//2], v[-1]))

# what the Rhizobiales / plant-associated subset looks like
rhizo = [a for a in acc_f if s1.get(a, {}).get("order") == "Rhizobiales"]
print("\nRhizobiales plasmids present:", len(rhizo),
      " total %.1f Mb" % (sum(lengths[a] for a in rhizo)/1e6))
