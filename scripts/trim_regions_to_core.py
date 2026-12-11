#!/usr/bin/env python3
"""Trim antiSMASH-format region GBKs to their core, for BiG-SCAPE.

usage (Biopython is in the bigscape env, not the system python):
  /home/zian/micromamba/envs/bigscape/bin/python scripts/trim_regions_to_core.py IN_DIR OUT_DIR

Why. A region GBK is the rule core plus a fixed neighbourhood on each side (rhizoSMASH:
10 kb). BiG-SCAPE weights its distance toward biosynthetic "anchor" domains, and rCGCs
have none, so on full regions the flanking genes dominate the comparison (FINDINGS 9).
Trimming to the core keeps only the genes the detection rule fired on, plus whatever
lies between them. BiG-SCAPE itself is unchanged; only its input is.

What is kept. The span from the first proto_core start to the last proto_core end
(several protoclusters in one region give their union). proto_core boundaries are CDS
boundaries, so no gene is cut. Every feature wholly inside the span is kept with shifted
coordinates. The region / protocluster / cand_cluster features extend into the flanks,
so they drop out, and one region feature spanning the trimmed record is added back with
the original /product and /contig_edge. BiG-SCAPE reads the product from it.
Works on rhizoSMASH rCGC regions and on antiSMASH BGC regions alike, so both cluster
types can be treated the same way.
"""
import os
import sys

from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, SeqFeature


def trim(path, out_path):
    recs = list(SeqIO.parse(path, "genbank"))
    if len(recs) != 1:
        raise ValueError("%s: %d records, expected 1" % (path, len(recs)))
    rec = recs[0]
    cores = [f for f in rec.features if f.type == "proto_core"]
    regions = [f for f in rec.features if f.type == "region"]
    if not cores or len(regions) != 1:
        raise ValueError("%s: %d proto_core, %d region features" % (path, len(cores), len(regions)))
    s = min(int(f.location.start) for f in cores)
    e = max(int(f.location.end) for f in cores)
    sub = rec[s:e]
    sub.id, sub.name, sub.description = rec.id, rec.name, rec.description
    sub.annotations = {k: v for k, v in rec.annotations.items()
                       if k in ("molecule_type", "topology", "data_file_division", "date",
                                "source", "organism", "taxonomy")}
    sub.annotations["molecule_type"] = "DNA"
    sub.annotations["topology"] = "linear"
    q = regions[0].qualifiers
    keep = {k: q[k] for k in ("product", "contig_edge", "region_number", "rules") if k in q}
    keep["note"] = ["trimmed to proto_core span %d..%d of the original region" % (s + 1, e)]
    sub.features.insert(0, SeqFeature(FeatureLocation(0, len(sub)), type="region",
                                      qualifiers=keep))
    n_cds = sum(1 for f in sub.features if f.type == "CDS")
    SeqIO.write(sub, out_path, "genbank")
    return len(rec), len(sub), n_cds


def main():
    src, dst = sys.argv[1], sys.argv[2]
    os.makedirs(dst, exist_ok=True)
    n, before, after, cds, bad = 0, 0, 0, 0, []
    for fn in sorted(os.listdir(src)):
        if not fn.endswith(".gbk"):
            continue
        try:
            a, b, c = trim(os.path.join(src, fn), os.path.join(dst, fn))
        except ValueError as err:
            bad.append(str(err))
            continue
        n, before, after, cds = n + 1, before + a, after + b, cds + c
    print("trimmed %d GBKs: %.1f -> %.1f kb mean length, %.1f CDS mean; %d skipped"
          % (n, before / max(n, 1) / 1e3, after / max(n, 1) / 1e3, cds / max(n, 1), len(bad)))
    for b in bad[:10]:
        print("  skipped:", b)


if __name__ == "__main__":
    main()
