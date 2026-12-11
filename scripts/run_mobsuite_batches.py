#!/usr/bin/env python3
"""MOB-suite mob_typer on every plasmid, in batches, restartable (stage 4).

usage: run_mobsuite_batches.py [--jobs P] [--batch N] [--only ACC,...]

Why batches: a single-plasmid mob_typer run costs ~25 s, almost all of it fixed start-up
(loading the Mash sketch of MOB-suite's plasmid database and its BLAST DBs), so 9,183
separate runs take ~10 h. `mob_typer --multi` types each sequence as an independent
plasmid in one run. Tested 2026-12-10 on the five validation plasmids: every field we
use (mobility, replicon, relaxase, MPF, oriT, cluster IDs, Mash neighbour) is identical
to single-plasmid runs. Only host range differed, for one plasmid: single mode silently
skips the cluster-based host range because it keeps the Mash distance as a string
(mob_typer.py: isinstance(..., float) check), so multi mode is the more complete one.
MOB host range is not used in the models anyway (FINDINGS uses Redondo-Salvo's).

Batches are dealt round-robin by size, so each holds a similar number of megabases.
Results are split back into one folder per plasmid, work/mobsuite/<ACC>/ (the layout of
the Nextflow MOBSUITE store, modules/optional.nf):
  mobtyper_results.txt  (sample_id = accession)   biomarkers.txt   mge.txt (only if any)
  batch.txt             which batch, and that --multi was used
Each folder is written as <ACC>.tmp and renamed, so a killed run leaves nothing that
looks finished. A plasmid missing from its batch's results is logged as a failure.
"""
import argparse
import csv
import io
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = "/home/zian/usal-plasmids"
FASTA = ROOT + "/raw/extracted/fasta_final_filtered"
STORE = ROOT + "/work/mobsuite"
BATCHES = ROOT + "/work/mobsuite_batches"
FAIL = ROOT + "/logs/mobsuite_failures.txt"
MASTER = ("/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis/"
          "derived/plasmid_master_table_ptu.csv")
MM = "/home/zian/opt/bin/micromamba"
ENV = dict(os.environ, MAMBA_ROOT_PREFIX="/home/zian/micromamba")


def read_tsv(path):
    if not os.path.isfile(path) or not os.path.getsize(path):
        return [], []
    with open(path) as fh:
        r = csv.reader(fh, delimiter="\t")
        rows = list(r)
    return rows[0], rows[1:]


def write_tsv(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def run_batch(name, accs):
    bd = os.path.join(BATCHES, name)
    shutil.rmtree(bd, ignore_errors=True)
    os.makedirs(os.path.join(bd, "tmp"))
    with open(os.path.join(bd, "input.fasta"), "w") as out:
        for a in accs:
            with open(os.path.join(FASTA, a + ".fasta")) as fh:
                out.write(fh.read().rstrip("\n") + "\n")
    t0 = time.time()
    cmd = [MM, "run", "-n", "mobsuite", "mob_typer", "--multi", "-n", "1",
           "-i", os.path.join(bd, "input.fasta"), "-a", os.path.join(bd, "tmp"),
           "-o", os.path.join(bd, "mobtyper_results.txt"),
           "--biomarker_report_file", os.path.join(bd, "biomarkers.txt"),
           "-g", os.path.join(bd, "mge.txt")]
    with open(os.path.join(bd, "mob_typer.log"), "w") as log:
        rc = subprocess.run(["nice", "-n", "10"] + cmd, stdout=log, stderr=subprocess.STDOUT,
                            env=ENV).returncode
    dt = time.time() - t0
    if rc != 0:
        return name, accs, [], "mob_typer exit %d" % rc, dt

    # split back per plasmid: results by sample_id, biomarkers by sseqid, MGEs by sample_id
    hdr, res = read_tsv(os.path.join(bd, "mobtyper_results.txt"))
    bh, bio = read_tsv(os.path.join(bd, "biomarkers.txt"))
    mh, mge = read_tsv(os.path.join(bd, "mge.txt"))
    first = lambda s: s.split()[0] if s else ""
    by_res = {first(r[0]): r for r in res}
    si = bh.index("sseqid") if bh else None
    mi = mh.index("sample_id") if mh else None
    done = []
    for a in accs:
        if a not in by_res:
            continue
        tmp, final = os.path.join(STORE, a + ".tmp"), os.path.join(STORE, a)
        shutil.rmtree(tmp, ignore_errors=True)
        os.makedirs(tmp)
        row = list(by_res[a])
        row[0] = a
        write_tsv(os.path.join(tmp, "mobtyper_results.txt"), hdr, [row])
        if bh:
            write_tsv(os.path.join(tmp, "biomarkers.txt"), bh,
                      [r for r in bio if first(r[si]) == a])
        mine = [r for r in mge if first(r[mi]) == a] if mh else []
        if mine:
            write_tsv(os.path.join(tmp, "mge.txt"), mh, mine)
        with open(os.path.join(tmp, "batch.txt"), "w") as fh:
            fh.write("%s\tmob_typer 3.1.9 --multi\t%d plasmids\n" % (name, len(accs)))
        shutil.rmtree(final, ignore_errors=True)
        os.rename(tmp, final)
        done.append(a)
    shutil.rmtree(os.path.join(bd, "tmp"), ignore_errors=True)
    os.remove(os.path.join(bd, "input.fasta"))
    return name, accs, done, "", dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--batch", type=int, default=100)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    with open(MASTER) as fh:
        rows = list(csv.DictReader(fh))
    if a.only:
        keep = set(a.only.split(","))
        rows = [r for r in rows if r["accession"] in keep]
    todo = [r for r in rows
            if not os.path.isfile(os.path.join(STORE, r["accession"], "mobtyper_results.txt"))]
    todo.sort(key=lambda r: -int(r["size_bp"]))
    nb = max(1, -(-len(todo) // a.batch))
    batches = {}
    for i, r in enumerate(todo):                 # round-robin by size: balanced megabases
        batches.setdefault("b%04d" % (i % nb), []).append(r["accession"])
    os.makedirs(STORE, exist_ok=True)
    print("%d plasmids to type (%d already done) in %d batches, %d parallel"
          % (len(todo), len(rows) - len(todo), len(batches), a.jobs), flush=True)
    n_ok = n_fail = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        futs = [ex.submit(run_batch, k, v) for k, v in sorted(batches.items())]
        for i, f in enumerate(as_completed(futs), 1):
            name, accs, done, err, dt = f.result()
            missing = sorted(set(accs) - set(done))
            n_ok += len(done)
            n_fail += len(missing)
            if missing:
                with open(FAIL, "a") as fh:
                    for m in missing:
                        fh.write("%s\t%s\t%s\n" % (m, name, err or "absent from batch results"))
            print("%s  %3d/%d %s  %3d typed  %2d failed  %6.0fs %s"
                  % (time.strftime("%H:%M:%S"), i, len(batches), name, len(done), len(missing),
                     dt, err), flush=True)
    print("done: %d typed, %d failed" % (n_ok, n_fail))
    sys.exit(1 if n_fail else 0)


if __name__ == "__main__":
    main()
