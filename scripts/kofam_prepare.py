#!/usr/bin/env python3
"""Extract every protein in the rCGC regions of one rhizoSMASH run, for KofamScan.

usage: kofam_prepare.py [run1|run2]      (default run2, the Prokka-based run)

Scope is the rCGC regions, not the whole proteome: the question KofamScan answers here
is whether the rCGC calls are right, and Prokka already annotates everything else.

Every CDS in a region is written, flanks included, but tagged with its rhizoSMASH role:
  catabolic             a gene the rule itself requires (its HMM profile fired)
  catabolic-additional  a supporting gene the rule recognises
  (blank)               neighbourhood padding
For rule genes, the rule and the profile come from /gene_functions, e.g.
"catabolic (rule-based-clusters) IAA-biosyn_IAM: Amidase". The validation compares that
profile with the KO KofamScan assigns, gene by gene.

Writes work/kofam/<run>/proteins.faa and derived/rcgc_region_genes_<run>.csv.
Protein IDs are <ACC>|r<region>|<n>, unique and free of characters KofamScan dislikes.
"""
import glob
import os
import re
import sys

import pandas as pd

RUN = sys.argv[1] if len(sys.argv) > 1 else "run2"
from usal_paths import KOFAM, RHIZO1, RHIZO2, derived
SRC = {"run1": RHIZO1, "run2": RHIZO2}[RUN]
OUT = os.path.join(KOFAM, RUN)
FEAT = re.compile(r"^     (\S+)\s+(\S.*)$")
QUAL = re.compile(r'^                     /([^=]+)(?:=(.*))?$')


def features(text):
    """Yield (key, location, {qualifier: [values]}) from a GenBank FEATURES table.
    Values are lists: a qualifier can repeat (a gene may carry several gene_functions)."""
    body = text.split("\nFEATURES", 1)[1].split("\nORIGIN")[0].splitlines()[1:]
    key = loc = None
    quals, cur = {}, None
    for line in body + ["     END_ x"]:
        m = FEAT.match(line)
        if m:
            if key:
                yield key, loc, {k: [v.strip('"') for v in vs] for k, vs in quals.items()}
            key, loc, quals, cur = m.group(1), m.group(2), {}, None
            continue
        q = QUAL.match(line)
        if q:
            cur = q.group(1)
            quals.setdefault(cur, []).append(q.group(2) or "")
        elif cur is not None:
            sep = "" if cur == "translation" else " "
            quals[cur][-1] += sep + line.strip()
        else:
            loc += line.strip()


os.makedirs(OUT, exist_ok=True)
rows, n = [], 0
with open(os.path.join(OUT, "proteins.faa"), "w") as faa:
    for path in sorted(glob.glob(os.path.join(SRC, "*", "*.region*.gbk"))):
        acc = os.path.basename(os.path.dirname(path))
        region = int(re.search(r"\.region(\d+)\.gbk$", path).group(1))
        i = 0
        for key, loc, q in features(open(path, encoding="utf-8", errors="replace").read()):
            if key != "CDS" or not q.get("translation"):
                continue
            i += 1
            pid = "%s|r%03d|%04d" % (acc, region, i)
            # "catabolic (rule-based-clusters) RULE: PROFILE"  -> a rule's required gene
            # "catabolic-additional (rule-based-clusters) PROFILE" -> supporting, no rule named
            core, extra = [], []
            for gf in q.get("gene_functions", []):
                m = re.match(r"catabolic \(rule-based-clusters\)\s+([^:]+):\s*(.+)$", gf)
                if m:
                    core.append((m.group(1).strip(), m.group(2).strip()))
                    continue
                m = re.match(r"catabolic-additional \(rule-based-clusters\)\s+(.+)$", gf)
                if m:
                    extra.append(m.group(1).strip())
            tr = q["translation"][0]
            rows.append({"protein_id": pid, "accession": acc, "region": region,
                         "locus_tag": q.get("locus_tag", [""])[0], "location": loc,
                         "gene_kind": q.get("gene_kind", [""])[0],
                         "rule": ";".join(sorted({r for r, _ in core})),
                         "profile": ";".join(sorted({p for _, p in core})),
                         "additional_profile": ";".join(sorted(set(extra))),
                         "product": q.get("product", [""])[0], "length_aa": len(tr)})
            faa.write(">%s\n%s\n" % (pid, tr.rstrip("*")))
            n += 1

G = pd.DataFrame(rows)
G.to_csv(derived("rcgc_region_genes_%s.csv" % RUN), index=False)
print("%s: %d region GBKs, %d proteins written to %s/proteins.faa"
      % (RUN, G.groupby(["accession", "region"]).ngroups, n, OUT))
print(G.gene_kind.replace("", "(flank)").value_counts().to_string())
G = G.fillna("")
print("core genes (gene_kind catabolic) with no parsed rule:",
      int(((G.gene_kind == "catabolic") & (G.rule == "")).sum()))
print("additional genes with no parsed profile:",
      int(((G.gene_kind == "catabolic-additional") & (G.additional_profile == "")).sum()))
