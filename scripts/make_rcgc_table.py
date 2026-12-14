"""The rCGC catalogue: every run-2 rCGC with its plasmid, species and all metadata we hold.

One rCGC = one rhizoSMASH region (the unit every count in the paper uses; 1,507 on 679
plasmids). A region can hold more than one rule hit (protocluster), so the hits get their
own table (1,802).

Sources, all already in the project except the NCBI fetch:
  rhizoSMASH run 2 JSON            region and core coordinates, contig edge, candidate kind
  derived/run2/rcgc_protoclusters  rule hits; rule files give category, description, tier
  derived/rcgc_region_genes_run2   CDS per region, core genes and their Prokka products
  derived/rcgc_kofam_support       KOfam state per hit; rcgc_keep_* the sensitivity sets
  derived/rcgc_run1_vs_run2        whether run 1 (Prodigal) found the same hit
  derived/run2/bigscape_clusters   BiG-SCAPE families (core-trimmed rCGCs)
  derived/bgc_regions_2023, eps/eps_protoclusters   overlaps with antiSMASH 2023 and epsSMASH
  plasmid tables (File S1, Redondo-Salvo PTU, MOB-suite, epsSMASH counts)
  derived/ncbi_metadata.csv        strain, isolation source, host, place, date (fetch script)

Writes derived/rcgc_table_run2.csv, derived/rcgc_rule_hits_run2.csv and
docs/PlasmidProject_rCGC_Table_<date>.xlsx (README, rCGCs, Rule hits, Plasmids, Rules,
Columns). Coordinates are 1-based and inclusive, on the plasmid sequence as deposited.
"""
import json
import os
import re
from datetime import date

import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from usal_paths import DATA, REPO, RHIZO2, derived

TODAY = date.today().isoformat()
XLSX = os.path.join(REPO, "docs", "PlasmidProject_rCGC_Table_%s.xlsx" % TODAY)
RULE_DIR = os.path.join(DATA, "raw/rhizosmash_src/rhizosmash-rhizo-0.3.1/antismash/"
                              "detection/hmm_detection/cluster_rules")
HOST_RANGE = {"I": "species", "II": "genus", "III": "family", "IV": "order",
              "V": "class", "VI": "phylum"}


def read(name, **kw):
    return pd.read_csv(derived(name), **kw)


def joined(values):
    """Unique values in first-seen order, '; '-joined."""
    out = []
    for v in values:
        if isinstance(v, str) and v and v not in out:
            out.append(v)
    return "; ".join(out)


def union_bp(intervals):
    total, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            total += 0 if cur_e is None else cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    return total + (0 if cur_e is None else cur_e - cur_s)


# ---------------------------------------------------------------- rules (rule files)
rules = []
for tier in ("strict", "relaxed", "loose"):
    text = open(os.path.join(RULE_DIR, tier + ".txt")).read()
    for m in re.finditer(r"^RULE\s+(\S+)(.*?)(?=^RULE|\Z)", text, re.M | re.S):
        cat = re.search(r"CATEGORY\s+(.+)", m.group(2))
        desc = re.search(r"DESCRIPTION\s+(.+)", m.group(2))
        rules.append({"rule": m.group(1), "tier": tier,
                      "rule_category": cat.group(1).strip() if cat else "",
                      "rule_description": desc.group(1).strip() if desc else ""})
RULES = pd.DataFrame(rules).drop_duplicates("rule").set_index("rule")

# ---------------------------------------------------------------- rule hits
pcs = read("run2/rcgc_protoclusters.csv")
assert set(pcs.rule) <= set(RULES.index), set(pcs.rule) - set(RULES.index)

# region extents, edge flag and candidate kind from the run-2 JSON (0-based, end-exclusive)
regions, pc_ext = [], {}
for acc in sorted(pcs.accession.unique()):
    d = json.load(open(os.path.join(RHIZO2, acc, acc + ".json")))
    assert len(d["records"]) == 1
    rec = d["records"][0]
    edge = {int(f["qualifiers"]["region_number"][0]): f["qualifiers"]["contig_edge"][0] == "True"
            for f in rec["features"] if f["type"] == "region"}
    for i, a in enumerate(rec.get("areas", []), 1):  # i = regionNNN, as in analyse.py
        regions.append({"accession": acc, "region": i, "start0": a["start"], "end0": a["end"],
                        "contig_edge": edge[i],
                        "candidate_kind": joined(c["kind"] for c in a["candidates"])})
        for pc in a["protoclusters"].values():
            pc_ext[(acc, i, pc["product"], pc["core_start"], pc["core_end"])] = \
                (pc["start"], pc["end"])
R = pd.DataFrame(regions)
assert len(R) == 1507 and R.accession.nunique() == 679, (len(R), R.accession.nunique())

H = pcs.copy()
H["pc_start0"], H["pc_end0"] = zip(*[pc_ext[(r.accession, r.region, r.rule, r.core_start,
                                             r.core_end)] for r in H.itertuples()])
kof = read("rcgc_kofam_support.csv")
H = H.merge(kof[["accession", "region", "rule", "state", "frac_expected", "n_core",
                 "n_core_with_ko", "core_kos"]], on=["accession", "region", "rule"],
            how="left", validate="many_to_one")
for name in ("anchor", "nocontra"):
    keep = read("rcgc_keep_%s.csv" % name).assign(**{"kept_" + name: True})
    H = H.merge(keep, on=["accession", "region", "rule"], how="left", validate="many_to_one")
    H["kept_" + name] = H["kept_" + name].fillna(False).astype(bool)
r12 = read("rcgc_run1_vs_run2.csv").query("run == 'run2'")
H = H.merge(r12[["accession", "region", "rule", "core_start", "core_end", "status"]]
            .rename(columns={"status": "run1_status"}),
            on=["accession", "region", "rule", "core_start", "core_end"], how="left",
            validate="many_to_one")
assert H.run1_status.notna().all() and len(H) == 1802
H["rule_description"] = H.rule.map(RULES.rule_description)
H["rule_tier"] = H.rule.map(RULES.tier)
H["rcgc_id"] = H.accession + ".region" + H.region.map("{:03d}".format)

# ---------------------------------------------------------------- genes per region
G = read("rcgc_region_genes_run2.csv")
core = G[G.gene_kind == "catabolic"]
genes = pd.DataFrame({
    "n_cds": G.groupby(["accession", "region"]).size(),
    "n_core_genes": core.groupby(["accession", "region"]).size(),
    "n_additional_genes": G[G.gene_kind == "catabolic-additional"]
    .groupby(["accession", "region"]).size(),
    "core_gene_products": core.groupby(["accession", "region"]).product.agg(joined),
    "core_profiles": core.groupby(["accession", "region"]).profile.agg(
        lambda s: joined(p for v in s.dropna() for p in v.split(";"))),
}).reset_index()

# ---------------------------------------------------------------- overlaps
bgc = read("bgc_regions_2023.csv")
eps = read("eps/eps_protoclusters.csv")


def overlaps(r):
    b = bgc[(bgc.accession == r.accession) & (bgc.orig_start < r.end0) & (bgc.orig_end > r.start0)]
    e = eps[(eps.accession == r.accession) & (eps.pc_start < r.end0) & (eps.pc_end > r.start0)]
    bl = ["region%03d (%s; %d bp shared)" % (x.region, x.products,
                                     min(x.orig_end, r.end0) - max(x.orig_start, r.start0))
          for x in b.itertuples()]
    el = ["%s [%s]" % (x.rule, x.tier) for x in e.itertuples()]
    return pd.Series({"n_bgc2023_overlapping": len(b), "bgc2023_overlapping": "; ".join(bl),
                      "n_eps_overlapping": len(e), "eps_overlapping": joined(el)})


R = pd.concat([R, R.apply(overlaps, axis=1)], axis=1)

# ---------------------------------------------------------------- region summary
H = H.sort_values(["accession", "region", "core_start"])
hg = H.groupby(["accession", "region"])
summ = pd.DataFrame({
    "rules": hg.rule.agg(joined),
    "categories": hg.category.agg(joined),
    "n_rule_hits": hg.size(),
    "core_bp": hg.apply(lambda g: union_bp(zip(g.core_start, g.core_end))),
    "kofam_states": hg.apply(lambda g: "; ".join(
        "%s: %s" % (r, s if isinstance(s, str) else "uncurated")
        for r, s in zip(g.rule, g.state))),
    "counted_anchor_only": hg.kept_anchor.any(),
    "counted_no_contradicted": hg.kept_nocontra.any(),
    "run1_status": hg.apply(lambda g: "matched" if (g.run1_status == "matched").all()
                            else "run 2 only: " + joined(g.rule[g.run1_status != "matched"])),
}).reset_index()

bs = read("run2/bigscape_clusters.csv").query("type == 'rCGC'")
bs = bs.assign(accession=bs.bgc.str.rsplit(".region", n=1).str[0],
               region=bs.bgc.str.rsplit(".region", n=1).str[1].astype(int))
bs_cols = {"fam_0.30": "bigscape_family_c030", "famsize_0.30": "bigscape_family_size_c030",
           "x_species_0.30": "family_spans_species_c030", "x_genus_0.30": "family_spans_genera_c030",
           "x_order_0.30": "family_spans_orders_c030", "x_mob_0.30": "family_spans_mob_clusters_c030",
           "fam_0.50": "bigscape_family_c050", "fam_0.70": "bigscape_family_c070"}
bs = bs[["accession", "region"] + list(bs_cols)].rename(columns=bs_cols)
for c in [c for c in bs.columns if c.startswith("family_spans")]:
    bs[c] = bs[c].astype(bool)

R = (R.merge(summ, on=["accession", "region"], validate="one_to_one")
      .merge(genes, on=["accession", "region"], how="left", validate="one_to_one")
      .merge(bs, on=["accession", "region"], how="left", validate="one_to_one"))
assert R.bigscape_family_c030.notna().all() and R.n_cds.notna().all()
R["rcgc_id"] = R.accession + ".region" + R.region.map("{:03d}".format)
R["start"], R["end"] = R.start0 + 1, R.end0
R["length_bp"] = R.end - R.start + 1

# ---------------------------------------------------------------- plasmids
meta = read("run2/rcgc_counts_full.csv")
meta["host_range_rs"] = meta.host_range_rs.fillna("").astype(str).replace({"4": "IV", "6": "VI"})
mob = read("run2/mobsuite_typing.csv")
epsc = read("eps/eps_counts.csv")
ncbi = read("ncbi_metadata.csv", keep_default_na=False)
P = (meta.merge(mob, on="accession", how="left", validate="one_to_one")
         .merge(epsc[["accession", "n_eps_strict", "n_eps_relaxed", "n_eps_loose"]],
                on="accession", how="left", validate="one_to_one")
         .merge(ncbi, on="accession", how="left", validate="one_to_one"))
P = P[P.accession.isin(R.accession)].copy()
P["rcgc_per_mb"] = P.n_rcgc / P.mb
P["n_eps_all_tiers"] = P[["n_eps_strict", "n_eps_relaxed", "n_eps_loose"]].sum(axis=1)
P["host_range_meaning"] = P.host_range_rs.map(HOST_RANGE).fillna("")
P["rcgc_rules_on_plasmid"] = P.rcgc_rules.str.replace(";", "; ")
assert len(P) == 679 and (P.n_rcgc == P.accession.map(R.accession.value_counts())).all()

PLASMID_COLS = {
    "accession": "accession", "plasmid_name": "plasmid_name", "strain": "strain",
    "ncbi_definition": "ncbi_definition", "superkingdom": "superkingdom", "phylum": "phylum",
    "class": "class", "order": "order", "family": "family", "genus": "genus",
    "species": "species", "ncbi_organism": "ncbi_organism_now", "size_bp": "plasmid_size_bp",
    "topology": "topology", "n_rcgc": "n_rcgc_on_plasmid", "rcgc_per_mb": "rcgc_per_mb",
    "n_bgc": "n_bgc_2023", "n_eps_all_tiers": "n_eps_all_tiers", "n_eps_strict": "n_eps_strict",
    "ptu_rs": "ptu", "host_range_rs": "ptu_host_range_grade",
    "host_range_meaning": "ptu_host_range_up_to", "predicted_mobility": "mob_mobility",
    "rep_types": "mob_rep_types", "relaxase_types": "mob_relaxase_types",
    "mpf_type": "mob_mpf_type", "orit_types": "mob_orit_types",
    "primary_cluster_id": "mob_cluster_primary", "secondary_cluster_id": "mob_cluster_secondary",
    # MOB-suite's Mash nearest neighbour and predicted host range are deliberately NOT
    # carried here: 85% of these plasmids are in MOB-suite's own reference set, so the
    # neighbour is usually the plasmid itself and the host range is partly its own host.
    # They read as independent evidence and are not. No result in the project uses them.
    "n_mge": "n_is_transposon_hits",
    "isolation_source": "isolation_source", "host": "host", "geo_loc_name": "geo_loc_name",
    "collection_date": "collection_date", "lat_lon": "lat_lon",
    "env_broad_scale": "env_broad_scale", "env_local_scale": "env_local_scale",
    "env_medium": "env_medium", "biotic_relationship": "biotic_relationship",
    "host_disease": "host_disease", "biosample_other_env": "biosample_other_env",
    "bioproject": "bioproject", "biosample": "biosample", "assembly": "assembly",
    "ncbi_fetched": "ncbi_fetched",
}
Pt = P[list(PLASMID_COLS)].rename(columns=PLASMID_COLS)
for c in ["n_eps_all_tiers", "n_eps_strict", "n_is_transposon_hits"]:
    Pt[c] = Pt[c].astype("Int64")

RCGC_COLS = ["rcgc_id", "accession", "region", "start", "end", "length_bp", "contig_edge",
             "rules", "categories", "n_rule_hits", "candidate_kind", "core_bp", "n_cds",
             "n_core_genes", "n_additional_genes", "core_gene_products", "core_profiles",
             "kofam_states", "counted_anchor_only", "counted_no_contradicted", "run1_status",
             "bigscape_family_c030", "bigscape_family_size_c030", "family_spans_species_c030",
             "family_spans_genera_c030", "family_spans_orders_c030",
             "family_spans_mob_clusters_c030", "bigscape_family_c050", "bigscape_family_c070",
             "n_bgc2023_overlapping", "bgc2023_overlapping", "n_eps_overlapping",
             "eps_overlapping"]
T = R[RCGC_COLS].merge(Pt, on="accession", validate="many_to_one") \
    .sort_values(["accession", "region"]).reset_index(drop=True)
for c in ["n_cds", "n_core_genes", "n_additional_genes", "bigscape_family_size_c030"]:
    T[c] = T[c].fillna(0).astype(int)

HITS = H.assign(core_start=H.core_start + 1, protocluster_start=H.pc_start0 + 1,
                protocluster_end=H.pc_end0, kofam_state=H.state.fillna("uncurated"))
HITS = HITS.rename(columns={"core_bp": "core_bp", "frac_expected": "kofam_frac_expected",
                            "n_core": "kofam_n_core_genes", "n_core_with_ko": "kofam_n_core_with_ko",
                            "core_kos": "kofam_core_kos", "kept_anchor": "counted_anchor_only",
                            "kept_nocontra": "counted_no_contradicted"})
HIT_COLS = ["rcgc_id", "accession", "region", "rule", "category", "rule_description",
            "rule_tier", "core_start", "core_end", "core_bp", "protocluster_start",
            "protocluster_end", "kofam_state", "kofam_frac_expected", "kofam_n_core_genes",
            "kofam_n_core_with_ko", "kofam_core_kos", "counted_anchor_only",
            "counted_no_contradicted", "run1_status"]
HITS = HITS[HIT_COLS].merge(Pt[["accession", "plasmid_name", "strain", "order", "genus",
                                "species", "plasmid_size_bp", "ptu", "mob_mobility",
                                "isolation_source", "host"]], on="accession")

rk = read("rule_kofam_support.csv")
RU = (HITS.groupby("rule").agg(category=("category", "first"),
                               rule_description=("rule_description", "first"),
                               rule_tier=("rule_tier", "first"), n_rule_hits=("rule", "size"),
                               n_rcgc=("rcgc_id", "nunique"), n_plasmids=("accession", "nunique"),
                               n_species=("species", "nunique"), n_orders=("order", "nunique"))
      .reset_index()
      .merge(rk[["rule", "support", "pct_anchor_core", "pct_consistent", "pct_contradicted",
                 "pct_silent", "top_core_kos", "top_core_prokka_products"]]
             .rename(columns={"support": "kofam_rule_support"}), on="rule", how="left")
      .sort_values(["category", "n_rcgc"], ascending=[True, False]))
RU["kofam_rule_support"] = RU.kofam_rule_support.fillna("uncurated")

T.to_csv(derived("rcgc_table_run2.csv"), index=False)
HITS.to_csv(derived("rcgc_rule_hits_run2.csv"), index=False)

# ---------------------------------------------------------------- column guide
GUIDE = [
    ("rCGCs", "rcgc_id", "accession.regionNNN, the rhizoSMASH region; same name as the region GenBank file and the BiG-SCAPE node", "rhizoSMASH run 2"),
    ("rCGCs", "region", "region number on the plasmid", "rhizoSMASH run 2"),
    ("rCGCs", "start / end / length_bp", "region on the plasmid, 1-based inclusive; includes rhizoSMASH's flanking neighbourhood", "rhizoSMASH run 2 JSON"),
    ("rCGCs", "contig_edge", "rhizoSMASH's flag: the region runs into a sequence end, so it may be cut (Prokka treats circular plasmids as linear). 71 touch the end; 1 more has its flank cut", "rhizoSMASH run 2 JSON"),
    ("rCGCs", "rules / categories / n_rule_hits", "rhizoSMASH rules that fired in the region, their substrate category, and the number of hits", "rhizoSMASH run 2"),
    ("rCGCs", "candidate_kind", "single, or how several hits combine (neighbouring, chemical_hybrid, interleaved)", "rhizoSMASH run 2 JSON"),
    ("rCGCs", "core_bp", "bp covered by the rule cores (union, without flanks)", "rhizoSMASH run 2"),
    ("rCGCs", "n_cds / n_core_genes / n_additional_genes", "Prokka CDS in the region; genes that satisfy a rule (core); other genes with a rule-related profile (additional)", "Prokka 1.14.6 + rhizoSMASH run 2"),
    ("rCGCs", "core_gene_products / core_profiles", "Prokka product names and pHMM profiles of the core genes", "Prokka 1.14.6 + rhizoSMASH run 2"),
    ("rCGCs", "kofam_states", "per rule hit: supported = the rule's anchor KO is on a core gene; consistent = a pathway KO, no anchor; contradicted = core genes carry KOs, none expected for the rule; silent = no core gene gets any KO; uncurated = rule has no expected-KO list", "KofamScan (derived/rcgc_kofam_support.csv)"),
    ("rCGCs", "counted_anchor_only / counted_no_contradicted", "TRUE if the rCGC stays in that sensitivity set (any of its hits kept)", "derived/rcgc_keep_anchor.csv, rcgc_keep_nocontra.csv"),
    ("rCGCs", "run1_status", "matched = run 1 (Prodigal gene calls) found the same hits", "derived/rcgc_run1_vs_run2.csv"),
    ("rCGCs", "bigscape_family_c030 (c050, c070)", "BiG-SCAPE gene cluster family of the core-trimmed rCGC at cutoff 0.30 (0.50, 0.70); 0.30 is the headline", "BiG-SCAPE 1.1.8 (derived/run2/bigscape_clusters.csv)"),
    ("rCGCs", "bigscape_family_size_c030", "number of rCGCs in that family", "BiG-SCAPE"),
    ("rCGCs", "family_spans_*_c030", "TRUE if family members sit in >= 2 species / genera / orders / MOB-suite plasmid clusters", "BiG-SCAPE + File S1 + MOB-suite"),
    ("rCGCs", "n_bgc2023_overlapping / bgc2023_overlapping", "2023 antiSMASH 6.1.1 BGC regions that share sequence with this rCGC region (flanks included): 2023 region number on the same plasmid, products, bp shared. In the Zenodo files these are <TAG>_1.regionNNN; share/prokka_naming maps them", "Zenodo 7816421 (derived/bgc_regions_2023.csv)"),
    ("rCGCs", "n_eps_overlapping / eps_overlapping", "epsSMASH protoclusters that share sequence with this rCGC region, rule [tier]", "epsSMASH (derived/eps/eps_protoclusters.csv)"),
    ("all", "accession, plasmid_name", "RefSeq accession and plasmid name as in File S1", "File S1 (Saati-Santamaria 2023)"),
    ("all", "superkingdom ... species", "taxonomy as in File S1; these are the names the analyses use", "File S1"),
    ("all", "ncbi_organism_now, ncbi_definition, strain", "organism name and definition line of the NCBI record today, and the strain; some genera were renamed after File S1 (e.g. Ochrobactrum -> Brucella)", "NCBI nuccore"),
    ("all", "plasmid_size_bp, topology", "plasmid length and topology", "File S1"),
    ("all", "n_rcgc_on_plasmid, rcgc_per_mb", "rCGCs on the plasmid and per Mb; compare rates per Mb, since counts grow with plasmid size", "rhizoSMASH run 2"),
    ("all", "n_bgc_2023", "antiSMASH BGCs on the plasmid in the 2023 paper", "File S1"),
    ("all", "n_eps_all_tiers, n_eps_strict", "epsSMASH clusters on the plasmid: all tiers, and the strict (named EPS types) tier", "epsSMASH (derived/eps/eps_counts.csv)"),
    ("all", "ptu, ptu_host_range_grade, ptu_host_range_up_to", "Plasmid Taxonomic Unit and its host-range grade (I species ... VI phylum); blank = no PTU", "Redondo-Salvo 2020, Supp Data 2"),
    ("all", "mob_*", "MOB-suite typing: mobility class, replicon, relaxase, mating-pair formation, oriT and plasmid clusters. The class is PREDICTED from gene content, not measured: conjugative = relaxase plus mating-pair genes; mobilizable = relaxase or an oriT match without them; non-mobilizable = neither, which does not mean it cannot move. MOB-suite's Mash nearest neighbour and predicted host range are left out on purpose: 85% of these plasmids are in its reference set, so the neighbour is usually the plasmid itself", "MOB-suite (derived/run2/mobsuite_typing.csv)"),
    ("all", "n_is_transposon_hits", "IS elements / transposons MOB-suite reports on the plasmid", "MOB-suite mge.txt"),
    ("all", "isolation_source, host, geo_loc_name, collection_date, lat_lon", "as submitted to NCBI; BioSample value when it has one, else the GenBank source feature; blank = not provided", "NCBI BioSample / nuccore"),
    ("all", "env_broad_scale, env_local_scale, env_medium, biotic_relationship, host_disease", "BioSample harmonized attributes, when given", "NCBI BioSample"),
    ("all", "biosample_other_env", "non-standard BioSample fields that describe the environment (e.g. 'environment', 'Habitat')", "NCBI BioSample"),
    ("all", "bioproject, biosample, assembly, ncbi_fetched", "NCBI links and the date they were fetched", "NCBI nuccore"),
    ("Rule hits", "core_start / core_end / core_bp", "the rule's core: from the first to the last core gene, 1-based inclusive", "rhizoSMASH run 2"),
    ("Rule hits", "protocluster_start / protocluster_end", "core plus rhizoSMASH's neighbourhood", "rhizoSMASH run 2 JSON"),
    ("Rule hits", "rule_description, rule_tier", "the rule's description and strictness tier in rhizoSMASH 0.3.1's rule files", "rhizoSMASH 0.3.1 source"),
    ("Rule hits", "kofam_state, kofam_frac_expected, kofam_n_core_genes, kofam_n_core_with_ko, kofam_core_kos", "KOfam result for this hit: state (see kofam_states), share of expected KOs found, core genes, core genes with a KO, and their KOs", "KofamScan"),
    ("Rules", "kofam_rule_support", "per rule: supported (>= 80% of hits anchor-supported), partial (50-80%), weak (< 50%), uncurated", "derived/rule_kofam_support.csv"),
    ("Rules", "pct_anchor_core ... pct_silent", "percent of the rule's hits in each KOfam state", "derived/rule_kofam_support.csv"),
]

# ---------------------------------------------------------------- workbook
FONT, BOLD = Font(name="Arial", size=10), Font(name="Arial", size=10, bold=True)
HEAD_FILLS = {"rcgc": "DCE6F1", "plasmid": "EBF1DE", "ncbi": "FDE9D9", "other": "F2F2F2"}
RCGC_SET = set(RCGC_COLS) | set(HIT_COLS)
NCBI_SET = {"isolation_source", "host", "geo_loc_name", "collection_date", "lat_lon",
            "env_broad_scale", "env_local_scale", "env_medium", "biotic_relationship",
            "host_disease", "biosample_other_env", "bioproject", "biosample", "assembly",
            "ncbi_fetched", "ncbi_organism_now", "ncbi_definition", "strain"}
WIDE = {"core_gene_products": 60, "core_profiles": 40, "kofam_states": 45, "rules": 32,
        "bgc2023_overlapping": 45, "eps_overlapping": 30, "ncbi_definition": 55,
        "isolation_source": 35, "biosample_other_env": 40, "rule_description": 40,
        "top_core_kos": 60, "top_core_prokka_products": 60, "kofam_core_kos": 30,
        "rcgc_rules_on_plasmid": 45, "species": 28, "ncbi_organism_now": 30, "host": 25,
        "geo_loc_name": 28, "rcgc_id": 24, "mob_rep_types": 22, "env_broad_scale": 25,
        "env_local_scale": 25, "env_medium": 25}
INT_FMT = {"plasmid_size_bp", "length_bp", "core_bp"}


def head_fill(col):
    key = "ncbi" if col in NCBI_SET else "rcgc" if col in RCGC_SET else "plasmid"
    return PatternFill("solid", fgColor=HEAD_FILLS[key])


def write_table(ws, df, ncbi_link=True):
    cols = list(df.columns)
    for j, c in enumerate(cols, 1):
        cell = ws.cell(row=1, column=j, value=c)
        cell.font, cell.fill = BOLD, head_fill(c)
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        ws.column_dimensions[get_column_letter(j)].width = WIDE.get(c, max(10, min(18, len(c) + 2)))
    acc_j = cols.index("accession") + 1 if "accession" in cols else None
    for i, row in enumerate(df.itertuples(index=False), 2):
        for j, v in enumerate(row, 1):
            if v is None or (not isinstance(v, str) and pd.isna(v)):
                v = None
            elif hasattr(v, "item"):
                v = v.item()
            cell = ws.cell(row=i, column=j, value=v)
            cell.font = FONT
            if cols[j - 1] in INT_FMT:
                cell.number_format = "#,##0"
            elif isinstance(v, float):
                cell.number_format = "0.00"
        if ncbi_link and acc_j:
            c = ws.cell(row=i, column=acc_j)
            c.hyperlink = "https://www.ncbi.nlm.nih.gov/nuccore/%s" % c.value
            c.font = Font(name="Arial", size=10, color="0563C1", underline="single")
    ws.freeze_panes = "C2" if acc_j == 2 else "B2"
    ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(cols)), len(df) + 1)
    ws.row_dimensions[1].height = 30


wb = Workbook()
rd = wb.active
rd.title = "README"
wb.create_sheet("rCGCs")
write_table(wb["rCGCs"], T)
wb.create_sheet("Rule hits")
write_table(wb["Rule hits"], HITS)
wb.create_sheet("Plasmids")
write_table(wb["Plasmids"], Pt.assign(rcgc_rules_on_plasmid=P.rcgc_rules_on_plasmid.values)
            .sort_values("accession"))
wb.create_sheet("Rules")
write_table(wb["Rules"], RU, ncbi_link=False)
gd = wb.create_sheet("Columns")
write_table(gd, pd.DataFrame(GUIDE, columns=["sheet", "column", "meaning", "source"]),
            ncbi_link=False)
for col, w in zip("ABCD", (10, 42, 100, 50)):
    gd.column_dimensions[col].width = w

n = len(T) + 1
n_scored = int(meta.n_rcgc.notna().sum())
n_all = len(read("plasmid_master_table.csv"))
n_renamed = int((Pt.ncbi_organism_now != "").sum() - sum(
    g.split()[0] in o for g, o in zip(Pt.species, Pt.ncbi_organism_now) if o))
n_contra, n_curated = int((kof.state == "contradicted").sum()), int(kof.state.notna().sum())
lines = [
    ("rCGC catalogue, rhizoSMASH run 2", None),
    ("Built %s by scripts/make_rcgc_table.py" % TODAY, None),
    (None, None),
    ("Counts (live formulas over the sheets)", None),
    ("rCGCs (rhizoSMASH regions)", "=COUNTA(rCGCs!A2:A%d)" % n),
    ("rule hits (protoclusters)", "=COUNTA('Rule hits'!A2:A%d)" % (len(HITS) + 1)),
    ("plasmids carrying >= 1 rCGC", "=COUNTA(Plasmids!A2:A%d)" % (len(Pt) + 1)),
    ("rules that fired", "=COUNTA(Rules!A2:A%d)" % (len(RU) + 1)),
    ("rCGCs flagged at a sequence end (contig_edge)", "=COUNTIF(rCGCs!G2:G%d,TRUE)" % n),
    ("plasmids with an NCBI isolation source", '=COUNTIF(Plasmids!%s2:%s%d,"?*")' % (
        (get_column_letter(list(Pt.columns).index("isolation_source") + 1),) * 2 + (len(Pt) + 1,))),
    ("plasmids with an NCBI host", '=COUNTIF(Plasmids!%s2:%s%d,"?*")' % (
        (get_column_letter(list(Pt.columns).index("host") + 1),) * 2 + (len(Pt) + 1,))),
    (None, None),
    ("Sheets", None),
    ("rCGCs", "one row per rCGC, with its plasmid, taxonomy, mobility and NCBI isolation metadata"),
    ("Rule hits", "one row per rule hit inside an rCGC, with KOfam support"),
    ("Plasmids", "one row per plasmid that carries rCGCs"),
    ("Rules", "the rhizoSMASH rules that fired: description, counts, KOfam support"),
    ("Columns", "what every column means and where it comes from"),
    (None, None),
    ("Read before use", None),
    ("Pipeline", "Prokka 1.14.6 gene calls -> rhizoSMASH 0.3.1 (run 2, strictness loose; every hit is from a strict-tier rule). %s of %s plasmids scored; the rest have no Prokka CDS." % (format(n_scored, ","), format(n_all, ","))),
    ("Coordinates", "1-based, inclusive, on the plasmid as deposited (Zenodo 7816421). Regions include rhizoSMASH's flanks; cores do not."),
    ("Taxonomy", "species and lineage are File S1's, as used in all analyses. ncbi_organism_now is today's NCBI name; for %d of %d plasmids its genus differs, mostly renames since File S1 (e.g. Ochrobactrum -> Brucella)." % (n_renamed, len(Pt))),
    ("Rates", "rCGC counts grow with plasmid size: compare rates per Mb (rcgc_per_mb), not raw counts."),
    ("KOfam", "KOfam contradicts %d of the %s curated rule calls. The paper's results are checked with them removed (counted_no_contradicted) and with anchor-supported calls only (counted_anchor_only)." % (n_contra, format(n_curated, ","))),
    ("NCBI metadata", "fetched %s, as submitted, not curated. Blank means not provided. Free text: needs curation before any habitat analysis." % ncbi.ncbi_fetched.iloc[0]),
    ("Colours", "blue headers = rCGC fields, green = plasmid fields, orange = NCBI fields. Accessions link to NCBI."),
]
for i, (a, b) in enumerate(lines, 1):
    ca, cb = rd.cell(row=i, column=1, value=a), rd.cell(row=i, column=2, value=b)
    ca.font = Font(name="Arial", size=14 if i == 1 else 10, bold=i == 1 or (a and b is None))
    cb.font = FONT
    cb.alignment = Alignment(wrap_text=True, vertical="top")
    ca.alignment = Alignment(vertical="top")
rd.column_dimensions["A"].width = 40
rd.column_dimensions["B"].width = 110
wb.save(XLSX)

print("rCGCs: %d on %d plasmids, %d species, %d orders; rule hits %d; rules %d"
      % (len(T), T.accession.nunique(), T.species.nunique(), T.order.nunique(), len(HITS), len(RU)))
print("contig edge %d; overlap a 2023 BGC %d; overlap an EPS cluster %d; run1 not matched %d"
      % (T.contig_edge.sum(), (T.n_bgc2023_overlapping > 0).sum(),
         (T.n_eps_overlapping > 0).sum(), (T.run1_status != "matched").sum()))
print("NCBI fields filled (rCGCs): isolation_source %d, host %d, geo_loc_name %d"
      % tuple((T[c] != "").sum() for c in ("isolation_source", "host", "geo_loc_name")))
print("wrote derived/rcgc_table_run2.csv, derived/rcgc_rule_hits_run2.csv,", os.path.relpath(XLSX, REPO))
