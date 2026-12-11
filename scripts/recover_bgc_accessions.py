"""Map the 2023 antiSMASH BGC region files back to their plasmid accessions.

The problem: Zaki's pipeline ran Prokka 1.14.6 before antiSMASH, and Prokka renamed every
record to <TAG>_1, with TAG an 8-letter locus-tag prefix, and replaced the definition line
with "Genus species strain strain.". So BGCs/OOHEMKKK_1.region001.gbk names no plasmid.
The BGC *counts* per plasmid were usable all along (File S1), but the region files - with
coordinates, products and gene content - could not be tied to a replicon.

The fix: Prokka does not invent TAG at random. When no --locustag is given it derives it
from the input file: MD5 of the FASTA file bytes, as uppercase hex, digits 0-9 mapped to
the letters G-P, first 8 characters. Recomputing that over the 9,183 Zenodo FASTAs
recovers every tag. The FASTAs must be byte-identical to the ones Prokka saw, which is
itself a check on provenance.

Checks: every tag maps to exactly one accession; no two FASTAs collide on a tag; each
plasmid's number of region files equals its n_bgc in File S1; every region's original
coordinates fall inside the plasmid.

Writes derived/bgc_regions_2023.csv, one row per BGC region (1,560 expected).
"""
import glob
import hashlib
import os
import re
import zipfile
from collections import Counter

import pandas as pd

from usal_paths import FASTA, BGC_ZIP as ZIP, derived
DIGITS_TO_GP = str.maketrans("0123456789", "GHIJKLMNOP")


def prokka_tag(path):
    """Prokka 1.14.x default locus_tag: MD5 of the file, uppercase, digits -> G-P, 8 chars."""
    h = hashlib.md5(open(path, "rb").read()).hexdigest().upper()
    return h.translate(DIGITS_TO_GP)[:8]


tag_to_acc, collisions = {}, []
for p in sorted(glob.glob(os.path.join(FASTA, "*.fasta"))):
    acc, tag = os.path.basename(p)[:-6], prokka_tag(p)
    if tag in tag_to_acc:
        collisions.append((tag, tag_to_acc[tag], acc))
    tag_to_acc[tag] = acc
print("FASTAs hashed: %d, tag collisions: %d" % (len(tag_to_acc) + len(collisions), len(collisions)))
assert not collisions, collisions

rows = []
z = zipfile.ZipFile(ZIP)
for name in z.namelist():
    m = re.match(r"BGCs/([A-P]{8})_(\d+)\.region(\d+)\.gbk$", name)
    if not m:
        continue
    tag, contig, region = m.group(1), int(m.group(2)), int(m.group(3))
    text = z.read(name).decode("utf-8", errors="replace")
    feats = text.split("\nORIGIN")[0]
    start = re.search(r"Orig\. start\s+::\s+(\d+)", text)
    end = re.search(r"Orig\. end\s+::\s+(\d+)", text)
    reg = re.search(r"^     region\s+\S+\n((?:                     .*\n)+)", feats, re.M)
    prods = re.findall(r'/product="([^"]+)"', reg.group(1)) if reg else []
    edge = re.search(r'/contig_edge="([^"]+)"', reg.group(1)) if reg else None
    rows.append({"tag": tag, "accession": tag_to_acc.get(tag), "contig": contig,
                 "region": region, "orig_start": int(start.group(1)) if start else None,
                 "orig_end": int(end.group(1)) if end else None,
                 "products": ";".join(prods), "contig_edge": edge.group(1) if edge else None,
                 "file": os.path.basename(name)})
R = pd.DataFrame(rows)
print("region files: %d, distinct tags: %d, tags with no FASTA match: %d"
      % (len(R), R.tag.nunique(), R.accession.isna().sum()))
assert R.accession.notna().all()
assert (R.contig == 1).all(), "expected single-record inputs"

meta = pd.read_csv(derived("plasmid_master_table_ptu.csv"))
R = R.merge(meta[["accession", "size_bp", "order", "n_bgc"]], on="accession", how="left")

per = R.groupby("accession").size()
exp = meta.set_index("accession").n_bgc
exp = exp[exp > 0]
bad = (per.reindex(exp.index, fill_value=0) != exp)
extra = sorted(set(per.index) - set(exp.index))
print("plasmids: File S1 says %d carry BGCs, region files cover %d; count mismatches %d, "
      "unexpected plasmids %d" % (len(exp), len(per), int(bad.sum()), len(extra)))
assert not bad.any() and not extra

out_of_bounds = R[(R.orig_start < 0) | (R.orig_end > R.size_bp)]
print("regions with coordinates outside their plasmid: %d" % len(out_of_bounds))
assert out_of_bounds.empty and R.orig_start.notna().all()

R = R.drop(columns=["n_bgc"]).sort_values(["accession", "region"])
R.to_csv(derived("bgc_regions_2023.csv"), index=False)
print("wrote derived/bgc_regions_2023.csv (%d BGC regions on %d plasmids)"
      % (len(R), R.accession.nunique()))
print("products, top 10:", ", ".join("%s %d" % kv for kv in Counter(
    p for s in R.products for p in s.split(";")).most_common(10)))
