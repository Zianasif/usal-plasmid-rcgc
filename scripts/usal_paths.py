"""Every path the scripts read or write, in one place.

The defaults are the local layout: the repo on OneDrive, bulk data under
/home/zian/usal-plasmids. Run by hand, every script behaves exactly as before.
The Nextflow pipeline (main.nf) sets these environment variables to a task's staged
inputs, so the same code runs both ways:

  USAL_REPO     repo root (File S1/S2 live here)
  USAL_DATA     bulk data root
  USAL_S1       File S1 xlsx            USAL_S2       File S2 xlsx
  USAL_RS       Redondo-Salvo SuppData 5 xlsx (PTU assignments)
  USAL_BGC_ZIP  the 2023 antiSMASH BGC archive (Zenodo)
  USAL_FASTA    folder of the 9,183 plasmid FASTAs
  USAL_DERIVED  folder of derived tables: read from and written to
  USAL_RHIZO1   rhizoSMASH run 1 dirs (<ACC>/<ACC>.json, region GBKs)
  USAL_PROKKA   Prokka dirs (<ACC>/<ACC>.gbk, .ok once checked)
  USAL_RHIZO2   rhizoSMASH run 2 dirs
  USAL_KOFAM    KofamScan input/output root
  USAL_BIGSCAPE BiG-SCAPE subset root
  USAL_RCGC_KEEP  optional CSV (accession, region, rule) of the rCGCs to count; unset =
                count every rCGC. Written by kofam_support.py for the KOfam sensitivity
                runs (scripts/run_analyses.sh run2_nocontra | run2_anchor).
"""
import os


def _env(name, default):
    return os.environ.get(name) or default


REPO = _env("USAL_REPO", "/mnt/c/Users/ziana/OneDrive/Desktop/USAL Analysis")
DATA = _env("USAL_DATA", "/home/zian/usal-plasmids")

S1_XLSX = _env("USAL_S1", os.path.join(REPO, "spectrum.01523-23-s0001.xlsx"))
S2_XLSX = _env("USAL_S2", os.path.join(REPO, "spectrum.01523-23-s0002 (1).xlsx"))
RS_XLSX = _env("USAL_RS", os.path.join(DATA, "raw/redondo_salvo/SuppData_5.xlsx"))
BGC_ZIP = _env("USAL_BGC_ZIP", os.path.join(DATA, "raw/zenodo/BGCs_antismash.zip"))
FASTA = _env("USAL_FASTA", os.path.join(DATA, "raw/extracted/fasta_final_filtered"))

DERIVED = _env("USAL_DERIVED", os.path.join(REPO, "derived"))
RHIZO1 = _env("USAL_RHIZO1", os.path.join(DATA, "work/rhizo"))
PROKKA = _env("USAL_PROKKA", os.path.join(DATA, "work/prokka"))
RHIZO2 = _env("USAL_RHIZO2", os.path.join(DATA, "work/rhizo_prokka"))
KOFAM = _env("USAL_KOFAM", os.path.join(DATA, "work/kofam"))
BIGSCAPE = _env("USAL_BIGSCAPE", os.path.join(DATA, "work/bigscape_subset"))


def rcgc_keep():
    """None, or the set of (accession, region, rule) rCGCs to count (USAL_RCGC_KEEP)."""
    path = os.environ.get("USAL_RCGC_KEEP")
    if not path:
        return None
    import csv
    with open(path) as fh:
        return {(r["accession"], int(r["region"]), r["rule"]) for r in csv.DictReader(fh)}


def derived(name):
    """Path of a derived table."""
    return os.path.join(DERIVED, name)
