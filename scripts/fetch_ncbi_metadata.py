"""Fetch isolation metadata from NCBI for the plasmids that carry run-2 rCGCs.

File S1 gives taxonomy but nothing on where a strain came from. NCBI has two sources:
  - the nuccore record's source feature (strain, host, isolation_source, country, ...);
    fetched as a 1-bp slice (seq_start=1, seq_stop=1) so only the header comes back;
  - the BioSample it links to (DBLINK), whose harmonized attributes are usually richer.
A BioSample value wins when it says something; placeholders such as "Missing" or
"not applicable" count as empty. Raw responses are cached under
$USAL_DATA/raw/ncbi/ (re-runs reuse them), parsed output goes to
derived/ncbi_metadata.csv. NCBI records are as of the fetch date, not File S1's snapshot.

  python3 scripts/fetch_ncbi_metadata.py          # plasmids carrying run-2 rCGCs
  python3 scripts/fetch_ncbi_metadata.py --all    # all 9,183
"""
import argparse
import os
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date

import pandas as pd

from usal_paths import DATA, derived

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CACHE = os.path.join(DATA, "raw", "ncbi")
BATCH = 100
EMPTY = re.compile(r"^(missing|not applicable|not collected|not provided|unknown|none|"
                   r"n/?a|na|-|\.|null|restricted access|not available|unspecified)"
                   r"(:.*)?$", re.I)
SOURCE_QUALS = ["organism", "strain", "isolate", "host", "isolation_source", "country",
                "geo_loc_name", "collection_date", "lat_lon", "plasmid", "culture_collection"]
BS_HARMONIZED = ["isolation_source", "host", "geo_loc_name", "collection_date", "lat_lon",
                 "env_broad_scale", "env_local_scale", "env_medium", "host_disease",
                 "biotic_relationship", "strain", "isolate", "sample_type"]
OTHER_ENV = re.compile(r"environment|habitat|ecosystem|source|niche|isolated", re.I)


def clean(v):
    v = re.sub(r"\s+", " ", (v or "")).strip()
    return "" if EMPTY.match(v) else v


def efetch(params, path):
    """GET once, cache to path; reuse the cache on later runs."""
    if os.path.isfile(path) and os.path.getsize(path) > 0:
        return open(path, encoding="utf-8").read()
    url = EUTILS + "?" + urllib.parse.urlencode(dict(params, tool="plasmid_metadata"))
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                text = r.read().decode("utf-8")
            break
        except Exception as e:  # rate limit or a dropped connection: back off and retry
            print("  retry %d (%s)" % (attempt + 1, e), file=sys.stderr)
            time.sleep(3 * (attempt + 1))
    else:
        raise RuntimeError("efetch failed: " + url)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(text)
    time.sleep(0.4)  # under NCBI's 3 requests/s without an API key
    return text


def parse_genbank_headers(text):
    """One dict per record: VERSION, DEFINITION, DBLINK ids and source qualifiers."""
    out = []
    for rec in text.split("\n//"):
        m = re.search(r"^VERSION\s+(\S+)", rec, re.M)
        if not m:
            continue
        d = {"ncbi_version": m.group(1)}
        dm = re.search(r"^DEFINITION\s+(.*?)\n(?=\S)", rec, re.M | re.S)
        d["ncbi_definition"] = re.sub(r"\s+", " ", dm.group(1)).rstrip(".") if dm else ""
        for key in ("BioProject", "BioSample", "Assembly"):
            km = re.search(r"%s:\s*(\S+)" % key, rec)
            d[key.lower()] = km.group(1).rstrip(",") if km else ""
        sm = re.search(r"^     source\s+\S+\n((?:                     .*\n?)+)", rec, re.M)
        quals = {}
        if sm:
            block = sm.group(1)
            for qm in re.finditer(r'/(\w+)="(.*?)"', block, re.S):
                quals.setdefault(qm.group(1), re.sub(r"\s+", " ", qm.group(2)))
        for q in SOURCE_QUALS:
            d["gb_" + q] = clean(quals.get(q, ""))
        out.append(d)
    return out


def parse_biosamples(text):
    out = {}
    for bs in ET.fromstring(text).iter("BioSample"):
        acc = bs.get("accession")
        d = {"biosample_title": clean(bs.findtext("Description/Title"))}
        other = []
        for a in bs.iter("Attribute"):
            name, h, v = a.get("attribute_name", ""), a.get("harmonized_name"), clean(a.text)
            if not v:
                continue
            if h in BS_HARMONIZED:
                d.setdefault("bs_" + h, v)
            elif OTHER_ENV.search(name):
                other.append("%s: %s" % (name, v))
        d["bs_other_env"] = "; ".join(other)
        out[acc] = d
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="all 9,183 plasmids")
    args = ap.parse_args()
    if args.all:
        accs = sorted(pd.read_csv(derived("plasmid_master_table.csv")).accession)
    else:
        accs = sorted(pd.read_csv(derived("run2/rcgc_protoclusters.csv")).accession.unique())
    print("accessions: %d" % len(accs))

    rows = []
    for i in range(0, len(accs), BATCH):
        chunk = accs[i:i + BATCH]
        path = os.path.join(CACHE, "nuccore", "%s_%s_%d.gb" % (chunk[0], chunk[-1], len(chunk)))
        text = efetch({"db": "nuccore", "id": ",".join(chunk), "rettype": "gb",
                       "retmode": "text", "seq_start": 1, "seq_stop": 1}, path)
        rows += parse_genbank_headers(text)
    gb = pd.DataFrame(rows).drop_duplicates("ncbi_version")
    gb["accession"] = gb.ncbi_version
    missing = sorted(set(accs) - set(gb.accession))
    print("nuccore: %d of %d records returned; missing: %s"
          % (len(set(accs) & set(gb.accession)), len(accs), ", ".join(missing) or "none"))

    bss = sorted(s for s in gb.biosample.unique() if s)
    bsd = {}
    for i in range(0, len(bss), BATCH):
        chunk = bss[i:i + BATCH]
        path = os.path.join(CACHE, "biosample", "%s_%s_%d.xml" % (chunk[0], chunk[-1], len(chunk)))
        bsd.update(parse_biosamples(efetch(
            {"db": "biosample", "id": ",".join(chunk), "retmode": "xml"}, path)))
    print("biosamples: %d linked, %d returned" % (len(bss), len(bsd)))
    bs = pd.DataFrame.from_dict(bsd, orient="index").rename_axis("biosample").reset_index()

    df = pd.DataFrame({"accession": accs}).merge(gb, on="accession", how="left") \
        .merge(bs, on="biosample", how="left").fillna("")

    def pick(*cols):  # first informative value, BioSample before GenBank
        return df[list(cols)].replace("", pd.NA).bfill(axis=1).iloc[:, 0].fillna("")

    out = pd.DataFrame({
        "accession": df.accession,
        "ncbi_definition": df.ncbi_definition,
        "ncbi_organism": df.gb_organism,
        "strain": pick("gb_strain", "bs_strain", "gb_isolate", "bs_isolate"),
        "bioproject": df.bioproject, "biosample": df.biosample, "assembly": df.assembly,
        "isolation_source": pick("bs_isolation_source", "gb_isolation_source"),
        "host": pick("bs_host", "gb_host"),
        "geo_loc_name": pick("bs_geo_loc_name", "gb_geo_loc_name", "gb_country"),
        "collection_date": pick("bs_collection_date", "gb_collection_date"),
        "lat_lon": pick("bs_lat_lon", "gb_lat_lon"),
        "env_broad_scale": df.get("bs_env_broad_scale", ""),
        "env_local_scale": df.get("bs_env_local_scale", ""),
        "env_medium": df.get("bs_env_medium", ""),
        "biotic_relationship": df.get("bs_biotic_relationship", ""),
        "host_disease": df.get("bs_host_disease", ""),
        "biosample_other_env": df.get("bs_other_env", ""),
        "biosample_title": df.get("biosample_title", ""),
        "ncbi_fetched": date.today().isoformat(),
    })
    out.to_csv(derived("ncbi_metadata.csv"), index=False)
    filled = {c: int((out[c] != "").sum()) for c in
              ["strain", "biosample", "isolation_source", "host", "geo_loc_name",
               "collection_date", "env_broad_scale"]}
    print("wrote derived/ncbi_metadata.csv (%d rows); non-empty: %s" % (len(out), filled))


if __name__ == "__main__":
    main()
