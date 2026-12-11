#!/usr/bin/env python3
"""Check one Prokka GenBank: the naming fix, verified.

usage: check_prokka_gbk.py <ACC.gbk> <ACC> <size_bp>     exit 0 = pass, 1 = fail (reason on stderr)

The file must hold exactly one record:
- named by the accession (tbl2asn may put the ".1" version in a VERSION line, so the
  accession with or without its version is accepted);
- of the File S1 length;
- with no "Genus species" placeholder, which is what the 2023 output carried.
"""
import re
import sys


def gbk_check(path, acc, size):
    """None if the GenBank passes, else the reason it fails."""
    text = open(path, encoding="utf-8", errors="replace").read()
    loci = re.findall(r"^LOCUS\s+(\S+)\s+(\d+) bp", text, re.M)
    if len(loci) != 1:
        return "expected 1 record, found %d" % len(loci)
    name, length = loci[0]
    ids = {name}
    for key in ("ACCESSION", "VERSION"):
        m = re.search(r"^%s\s+(\S+)" % key, text, re.M)
        if m:
            ids.add(m.group(1))
    if acc not in ids and acc.split(".")[0] not in ids:
        return "record named %s, not %s" % (sorted(ids), acc)
    if int(length) != size:
        return "length %s != File S1 %d" % (length, size)
    if "Genus species" in text:
        return "placeholder organism name in output"
    return None


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    why = gbk_check(sys.argv[1], sys.argv[2], int(sys.argv[3]))
    if why:
        sys.exit("FAIL %s: %s" % (sys.argv[2], why))
    print("OK %s" % sys.argv[2])
