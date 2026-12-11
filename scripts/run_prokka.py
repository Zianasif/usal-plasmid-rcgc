#!/usr/bin/env python3
"""Annotate every plasmid with Prokka 1.14.6, one run per plasmid, restartable.

usage: run_prokka.py [--jobs N] [--cpus C] [--limit K] [--only ACC,ACC,...]

Why Prokka 1.14.6: it is exactly what the 2023 paper ran before antiSMASH. Annotating
with it puts our rCGC calls on the same gene calls as Zaki's BGC calls: same DNA, same
genes, two detectors. (Bakta remains the better general annotator; it can follow on a
connection that can carry its 32 GB database.)

THE NAMING FIX. In 2023 every record came out as <TAG>_1, with TAG derived from the input
file's MD5, and the definition read "Genus species strain strain." Here every name is
set explicitly, and the result is checked:
  --prefix <ACC>          output files are <ACC>.gbk/.faa/... (default: PROKKA_<date>)
  --locustag <ACC-based>  locus tags readable back to the plasmid (default: MD5 letters)
  no --compliant/--centre those switches make Prokka rename the contigs
  --genus/--species/--strain/--plasmid from File S1, so the DEFINITION is real
After each run the .gbk must hold exactly one record whose name is the accession
(tbl2asn may drop the ".1" version into a VERSION line, so accession with or without
version is accepted) and whose length equals File S1. Only then is .ok written.

Biology settings per plasmid:
  --gcode 4 for Mycoplasmatales/Entomoplasmatales (TGA = Trp), 11 otherwise
  --kingdom Archaea for archaeal plasmids, Bacteria otherwise (tRNA/rRNA search and the
  annotation database; Prodigal's gene calls do not depend on it)
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

from check_prokka_gbk import gbk_check

MM = "/home/zian/opt/bin/micromamba"
ROOT = "/home/zian/usal-plasmids"
FASTA = ROOT + "/raw/extracted/fasta_final_filtered"
OUT = ROOT + "/work/prokka"
LOGD = ROOT + "/logs/prokka_runs"
FAIL = ROOT + "/logs/prokka_failures.txt"
MASTER = ("/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis/"
          "derived/plasmid_master_table_ptu.csv")
CODE4_ORDERS = {"Mycoplasmatales", "Entomoplasmatales"}
ENV = dict(os.environ, MAMBA_ROOT_PREFIX="/home/zian/micromamba")


def clean(s, fallback):
    """Prokka writes these into GenBank source fields: keep them to safe characters."""
    s = re.sub(r"[^A-Za-z0-9._()\-]", "_", (s or "").strip())
    return s or fallback


def locustag(acc):
    """NC_017536.1 -> NC017536. Uniqueness across the dataset is asserted in main()."""
    return re.sub(r"[^A-Za-z0-9]", "", acc.split(".")[0])


def run_one(row, cpus):
    acc = row["accession"]
    od = os.path.join(OUT, acc)
    if os.path.exists(os.path.join(od, ".ok")):
        return acc, "SKIP", 0.0
    os.makedirs(LOGD, exist_ok=True)
    if os.path.isdir(od):
        subprocess.run(["rm", "-rf", od], check=True)
    code = "4" if row["order"] in CODE4_ORDERS else "11"
    kingdom = "Archaea" if row["superkingdom"] == "Archaea" else "Bacteria"
    parts = row["species"].split(" ", 1)
    cmd = [MM, "run", "-n", "prokka", "prokka",
           "--outdir", od, "--prefix", acc, "--locustag", locustag(acc),
           "--kingdom", kingdom, "--gcode", code,
           "--genus", clean(row["genus"], "Unknown"),
           "--species", clean(parts[1] if len(parts) > 1 else "sp.", "sp."),
           "--strain", clean(acc, acc),
           "--plasmid", clean(row["plasmid_name"], "unnamed"),
           "--cpus", str(cpus),
           os.path.join(FASTA, acc + ".fasta")]
    t0 = time.time()
    with open(os.path.join(LOGD, acc + ".log"), "w") as log:
        log.write(" ".join(cmd) + "\n")
        log.flush()
        rc = subprocess.run(["/usr/bin/time", "-v"] + cmd, stdout=log,
                            stderr=subprocess.STDOUT, env=ENV).returncode
    dt = time.time() - t0
    gbk = os.path.join(od, acc + ".gbk")
    why = ("prokka exit %d" % rc) if rc != 0 or not os.path.isfile(gbk) \
        else gbk_check(gbk, acc, int(row["size_bp"]))
    if why:
        with open(FAIL, "a") as fh:
            fh.write("%s\t%s\n" % (acc, why))
        return acc, "FAIL " + why, dt
    open(os.path.join(od, ".ok"), "w").write("%.1f\n" % dt)
    return acc, "OK", dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--cpus", type=int, default=2)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(MASTER)))
    tags = [locustag(r["accession"]) for r in rows]
    assert len(set(tags)) == len(tags), "locus tag collision"
    if a.only:
        want = set(a.only.split(","))
        rows = [r for r in rows if r["accession"] in want]
    rows.sort(key=lambda r: -int(r["size_bp"]))     # long runs first, short tail
    if a.limit:
        rows = rows[:a.limit]
    os.makedirs(OUT, exist_ok=True)
    n, done = len(rows), 0
    with ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = [ex.submit(run_one, r, a.cpus) for r in rows]
        for f in as_completed(futs):
            acc, status, dt = f.result()
            done += 1
            print("%s %5d/%d %-16s %-5s %7.1fs" % (time.strftime("%H:%M:%S"), done, n,
                                                    acc, status, dt), flush=True)


if __name__ == "__main__":
    sys.exit(main())
