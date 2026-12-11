#!/usr/bin/env python3
"""What each rhizoSMASH rule SHOULD find, as KEGG orthologs: the key for the KofamScan check.

rhizoSMASH's profiles are Pfam/TIGRFAM/PANTHER/NCBIfam models, not KOs, so there is no
built-in profile -> KO key. This file is that key, curated by hand for the 49 rules that
fire on the plasmids, and resolved to KOs mechanically.

The curation is in EC numbers, not KO numbers: an EC names one enzyme activity
unambiguously, and it can be read straight off each rule's own text (the gene comments
in rhizoSMASH's cluster_rules/strict.txt, and the MetaCyc pathways its DESCRIPTION
cites). KO IDs are then looked up from KEGG's ko_list, so no KO number is typed by hand.
A few transporters and accessory proteins have no EC; they are matched by name pattern.

Two tiers per rule:
  anchor   the enzyme(s) the rule is named for and requires: its defining step.
           "Is this rCGC really what the rule says?" = does a rule-core gene carry one.
  pathway  the other enzymes of the same pathway that the rule's gene list names.
Rules whose mechanism cannot be read off the rule text are left without an anchor and
reported descriptively (Tyramine_Dopamine: DAO + OCD/mu-crystallin, which names neither
a tyramine nor a dopamine enzyme).

THIS TABLE IS A DRAFT FOR EXPERT REVIEW (Zian/Zaki): each line says where it came from.

usage: rule_expected_kos.py [ko_list path]     writes derived/rule_expected_kos.csv
"""
import gzip
import os
import re
import sys

import pandas as pd

from usal_paths import DATA, derived

KO_LIST = sys.argv[1] if len(sys.argv) > 1 else os.path.join(DATA, "db/kofam/ko_list")

# rule: (anchor ECs, pathway ECs, name patterns {tier: [regex]}, basis)
RULES = {
    # ---- Carbohydrate ------------------------------------------------------------------
    "Xylose": (["5.3.1.5"], ["2.7.1.17"], {},
               "xylA xylose isomerase, xylB xylulokinase (rule comments); MetaCyc XYLCAT-PWY"),
    "Fructose_PTS": (["2.7.1.202"], ["2.7.1.56"], {},
                     "PTS EIIABC fructose + PfkB (1-phosphofructokinase fruK)"),
    "Mannitol": (["1.1.1.17", "1.1.1.67", "1.1.1.138"], ["2.7.1.197"], {},
                 "Mannitol_dh(+_C) = mannitol(-1-P) dehydrogenase; mtlA PTS mannitol"),
    "Inositol": (["1.1.1.18", "4.2.1.44", "3.7.1.22", "5.3.1.30", "2.7.1.92"],
                 ["1.2.1.27", "4.1.2.29"], {},
                 "iolG, iolE, iolD, iolB, iolC (rule list); iolA MMSDH (RELATED), iolJ"),
    "Trehalose_PTS": (["3.2.1.93", "2.7.1.201"], [], {},
                      "treC trehalose-6-P hydrolase (Alpha-amylase + trehalose_treC), PTS treB"),
    "Trehalose_trehalase": (["3.2.1.28"], [], {},
                            "GH37 treA/treF or GH15 trehalase (rule comments)"),
    "Alpha-Diglucoside_phosphorylase": (["2.4.1.8", "2.4.1.64", "2.4.1.230", "2.4.1.216"],
                                        ["5.4.2.6"], {},
                                        "GH65 maltose/trehalose/kojibiose/trehalose-6-P "
                                        "phosphorylase (DESCRIPTION); bPGM beta-phosphoglucomutase"),
    "Sucrose_levan-detour": (["2.4.1.10", "3.2.1.26", "3.2.1.80", "3.2.1.65"], ["2.7.1.211"], {},
                             "GH68 levansucrase, GH32 invertase/fructanase; PTS sucrose"),
    "Sucrose_phosphorylase": (["2.4.1.7"], ["2.7.1.4"], {},
                              "sucrose_gtfA sucrose phosphorylase; PfkB fructokinase"),
    "Sucrose_hydrolase": (["3.2.1.26"], ["2.7.1.211", "2.7.1.4"], {},
                          "scrB sucrose-6-P hydrolase (GH32); PTS sucrose scrA, PfkB scrK"),
    "Xylan": (["3.2.1.8", "3.2.1.37"],
              ["3.2.1.55", "3.2.1.139", "3.1.1.72", "5.3.1.5", "2.7.1.17",
               "5.3.1.12"], {},
              "GH10/11 xylanase, GH3/30/39/43 beta-xylosidase (core); GH51 arabinofuranosidase, "
              "GH67/115 glucuronidase, AXE1 acetylxylan esterase, xylA, xylB, UxaC"),
    # ---- Organic acid ------------------------------------------------------------------
    "Glutarate_dioxygenase": (["1.14.11.64"], ["1.1.5.13", "1.1.99.2"], {},
                              "csiD glutarate hydroxylase, lhgO hydroxyglutarate oxidase; "
                              "MetaCyc PWY1G01-4"),
    "Glutarate_succinyl-CoA": (["1.3.8.6", "2.8.3.13"], [], {},
                               "gcdH glutaryl-CoA dehydrogenase, gcdG succinyl-CoA:glutarate "
                               "CoA-transferase; MetaCyc PWY-5280"),
    "Threonate_Erythronate": (["2.7.1.217", "2.7.1.219", "2.7.1.220", "4.1.1.104",
                               "5.3.1.35", "1.1.1.411", "1.1.1.408", "1.1.1.409", "1.1.1.410"],
                              [], {},
                              "otnK/dtnK kinase, otnC decarboxylase, otnI isomerase, ltnD, "
                              "pdxA2, dtnD (rule comments)"),
    "3-Oxoadipate": (["2.8.3.6"], ["2.3.1.174", "3.1.1.24"], {},
                     "pcaI/pcaJ 3-oxoadipate CoA-transferase; pcaF, pcaD (RELATED); "
                     "MetaCyc PWY-2361"),
    "2-Hydroxypentadienoate": (["4.1.3.39", "1.2.1.10"], ["4.2.1.80"], {},
                               "mhpE aldolase, mhpF acetaldehyde dehydrogenase (acylating), "
                               "mhpD hydratase; MetaCyc PWY-5162"),
    # ---- Amino acid --------------------------------------------------------------------
    "L-Proline": (["1.5.5.2", "1.2.1.88"], [], {},
                  "putB proline dehydrogenase, putC P5C dehydrogenase (putA); MetaCyc PROUT-PWY"),
    "D-Proline": (["1.21.4.1", "5.1.1.4"], [], {},
                  "prdA/prdB D-proline reductase, proline racemase; MetaCyc PWY-8186"),
    "LysArgOrn_decarboxylase": (["4.1.1.18", "4.1.1.19", "4.1.1.17"], ["2.6.1.82"],
                                {"pathway": [r"cadaverine.{0,3}lysine antiporter",
                                             r"putrescine.{0,3}ornithine antiporter",
                                             r"arginine.{0,3}agmatine antiporter"]},
                                "OKR (ornithine/lysine/arginine) decarboxylase; cadB/potE/adiC "
                                "antiporter, putrescine aminotransferase; MetaCyc PWY0-461"),
    "L-Lysine_monooxygenase": (["1.13.12.2", "3.5.1.30"], [], {},
                               "davB L-lysine monooxygenase, davA 5-aminovaleramidase; "
                               "MetaCyc PWY-5280"),
    "D-Lysine_aminoadipate": (["1.5.1.21", "1.5.1.1", "1.4.3.3"],
                              ["1.2.1.31", "1.5.3.7", "2.6.1.39"], {},
                              "dpkA piperideine-2-carboxylate reductase, amaD D-lysine oxidase; "
                              "amaA, amaB, amaC; MetaCyc PWY-5283"),
    "Glutamate_synthase": (["1.4.1.13", "1.4.1.14", "1.4.7.1"], [], {},
                           "gltB/gltD glutamate synthase (rule comments)"),
    "Glutamine_synthetase": (["6.3.1.2"], [], {}, "glnA (Gln-synt_C + Gln-synt_N)"),
    "Glutaminase": (["3.5.1.2"], ["2.3.2.2", "3.4.19.13"], {},
                    "glutaminase; ggt gamma-glutamyltransferase (rule comments)"),
    "Glutamate_dehydrogenase": (["1.4.1.2", "1.4.1.3", "1.4.1.4"], [], {},
                                "ELFV_dehydrog + Glu_dh = glutamate dehydrogenase"),
    "GABA_AMV": (["1.2.1.24", "1.2.1.16", "1.2.1.79", "1.2.1.20", "2.6.1.19", "2.6.1.48"], [],
                 {}, "davD/gabD semialdehyde dehydrogenase, davT/gabT aminotransferase; "
                     "MetaCyc PWY0-461, PWY-5280"),
    # ---- Amine -------------------------------------------------------------------------
    "Monoamine_Cu-dependent_oxidase": (["1.4.3.21"], ["1.2.1.39"], {},
                                       "Cu_amine_oxid (tynA/maoA primary-amine oxidase); "
                                       "Aldedh (feaB phenylacetaldehyde dehydrogenase)"),
    "Tyramine_Dopamine": ([], [], {},
                          "DAO + OCD_Mu_crystall: neither names a tyramine/dopamine enzyme; "
                          "left without an anchor, reported descriptively"),
    "Polyamine_gama-glutamylation": (["6.3.1.11", "3.5.1.94"], ["1.2.1.99", "2.6.1.82"],
                                     {"pathway": [r"gamma-glutamylputrescine oxidase"]},
                                     "puuA gamma-glutamylputrescine synthetase (Gln-synt_C), "
                                     "puuD hydrolase (Peptidase_C26); puuB, puuC, spuC"),
    # ---- Phytohormone ------------------------------------------------------------------
    "IAA-biosyn_IAM": (["1.13.12.3"], ["3.5.1.4"], {"anchor": [r"indoleacetamide hydrolase"]},
                       "iaaM tryptophan 2-monooxygenase (Amino_oxidase), iaaH (Amidase)"),
    "IAA-biosyn_IPyA": (["4.1.1.74"], [], {},
                        "ipdC indolepyruvate decarboxylase (indolpyr_decarb)"),
    "IAA-biosyn_IAN": (["4.2.1.84", "3.5.5.1"], ["3.5.1.4", "4.8.1.2"], {},
                       "nitrile hydratase alpha/beta, nitrilase; aldoxime dehydratase, amidase"),
    "IAA-degrad_iac": (["1.14.13.235"], [], {},
                       "iacA indole-3-acetate monooxygenase; MetaCyc PWY-2421 (iacB-I have no KO)"),
    "Phenylacetate": (["1.14.13.149", "6.2.1.30"],
                      ["5.3.3.18", "3.3.2.12", "1.2.1.91", "2.3.1.223", "1.1.1.35",
                       "4.2.1.17", "1.1.1.157"],
                      {"anchor": [r"ring-1,2-phenylacetyl-CoA epoxidase"]},   # PaaB/D/E: no EC
                      "paaABCDE epoxidase, paaK ligase; paaG, paaZ, paaJ, paaH, paaF; "
                      "MetaCyc PWY0-321"),
    "Salicylate_1-hydroxylase": (["1.14.13.1", "1.13.11.2"], [], {},
                                 "salA/nahG salicylate hydroxylase, nahH catechol "
                                 "2,3-dioxygenase; MetaCyc PWY-6183"),
    "Salicylate_5-hydroxylase": (["1.14.13.172"], ["1.13.11.4"], {},
                                 "nagGH salicylate 5-hydroxylase; gentisate 1,2-dioxygenase "
                                 "downstream; MetaCyc PWY-6224"),
    "Salicylate_CoA-ligase": (["6.2.1.65"], ["1.13.11.4"], {},
                              "sdgA/sdgB salicylate-CoA ligase, sdgC salicylyl-CoA "
                              "5-hydroxylase; MetaCyc PWY-6640"),
    # ---- Aromatic ----------------------------------------------------------------------
    "Catechol_ortho": (["1.13.11.1"], ["5.5.1.1", "5.3.3.4", "5.5.1.7"], {},
                       "catA catechol 1,2-dioxygenase; catB, catC (rule comments); "
                       "MetaCyc CATECHOL-ORTHO-CLEAVAGE-PWY"),
    "Protocatechuate_ortho": (["1.13.11.3"], ["5.5.1.2", "4.1.1.44", "3.1.1.24", "2.3.1.174"],
                              {}, "pcaGH protocatechuate 3,4-dioxygenase; pcaB, pcaC, pcaD, "
                                  "pcaF; MetaCyc PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY"),
    "Protocatechuate_para": (["1.13.11.8", "1.13.11.15", "1.13.11.16"],
                             ["1.2.1.60", "5.3.3.10", "4.1.1.68", "3.7.1.14", "1.1.1.312",
                              "3.1.1.57", "4.2.1.83", "4.1.3.17"], {},
                             "LigB extradiol: pcaA/ligAB, hpaD, mhpB (rule comments); hpaE, "
                             "hpaF, hpaG, mhpC, ligC/I/J/K; MetaCyc PWY-6336"),
    "Catechol_meta": (["1.13.11.2"],
                      ["1.2.1.85", "3.7.1.9", "4.1.1.77", "5.3.2.6", "4.2.1.80", "4.1.3.39",
                       "1.2.1.10"], {},
                      "dmpB/xylE catechol 2,3-dioxygenase; dmpC/xylG, dmpD/xylF, dmpH, xylH "
                      "and the 2-hydroxypentadienoate tail; MetaCyc PWY-5419"),
    "Gentisate": (["1.13.11.4"], ["5.2.1.4", "3.7.1.20", "1.14.13.172", "1.14.13.24"], {},
                  "gentisate 1,2-dioxygenase (rule comment); maleylpyruvate isomerase, "
                  "fumarylpyruvate hydrolase, upstream hydroxylases; MetaCyc PWY-6223"),
    "Benzoate": (["1.14.12.10", "1.3.1.25"], [], {},
                 "benABC benzoate 1,2-dioxygenase, benD cis-diol dehydrogenase"),
    "Anthranilate": (["1.14.12.1"], [], {},
                     "antABC / andAcAd anthranilate 1,2-dioxygenase"),
    "Naphthalene": (["1.14.12.12"],
                    ["1.3.1.29", "1.13.11.56", "5.99.1.4", "4.1.2.45", "1.2.1.65", "1.14.13.1"],
                    {}, "nahAaAbAcAd naphthalene 1,2-dioxygenase; nahB-G downstream"),
    "Vanillate": (["1.14.13.82"], [], {}, "vanAB vanillate O-demethylase (VanA_C + Rieske)"),
    # dehydroquinase (4.2.1.10) and shikimate DH (1.1.1.25) also serve shikimate
    # BIOSYNTHESIS (aroQ/aroD, aroE), so they cannot anchor a catabolic call: pathway only.
    "Quinate_Shikimate": (["1.1.5.8", "1.1.1.24", "1.1.1.282", "4.2.1.118"],
                          ["4.2.1.10", "1.1.1.25"], {},
                          "quiA/qsuD quinate dehydrogenase, quiC/qsuB dehydroshikimate "
                          "dehydratase (catabolic-specific); quiB/qsuC dehydroquinase; "
                          "MetaCyc QUINATEDEG-PWY"),
    "Xanthine": (["1.17.1.4", "1.17.3.2"], ["1.7.3.3", "3.5.2.17"],
                 {"anchor": [r"xanthine dehydrogenase"]},
                 "xdhABC molybdohydroxylase (rule comments); uricase, HIU hydrolase"),
    "Nicotinate": (["1.17.1.5", "1.13.11.9"], [], {"anchor": [r"nicotinate dehydrogenase"]},
                   "nicAB nicotinate 6-hydroxylase, nicX 2,5-dihydroxypyridine dioxygenase; "
                   "MetaCyc PWY-722"),
}


# KOs an EC pulls in that are not what the rule means: (rule, KO) -> reason
EXCLUDE = {
    ("Glutaminase", "K23265"): "PurQ/glutaminase: purine biosynthesis subunit",
    ("Quinate_Shikimate", "K13830"): "fungal pentafunctional AROM: shikimate biosynthesis",
    ("Quinate_Shikimate", "K13832"): "plant dehydroquinase/shikimate DH: biosynthesis",
}


def read_ko_list(path):
    op = gzip.open if path.endswith(".gz") else open
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path, op = path + ".gz", gzip.open
    with op(path, "rt") as fh:
        K = pd.read_csv(fh, sep="\t", usecols=["knum", "definition"])
    K["ecs"] = K.definition.str.extract(r"\[EC:([^\]]+)\]")[0].fillna("").str.split()
    return K


def resolve(K):
    rows = []
    ec_index = {}
    for knum, ecs, dfn in zip(K.knum, K.ecs, K.definition):
        for e in ecs:
            ec_index.setdefault(e, []).append((knum, dfn))
    for rule, (anchor, pathway, names, basis) in RULES.items():
        for tier, ecs in (("anchor", anchor), ("pathway", pathway)):
            for e in ecs:
                hits = ec_index.get(e, [])
                if not hits:
                    rows.append({"rule": rule, "tier": tier, "via": "EC " + e, "ko": "",
                                 "definition": "(no KO carries this EC)", "basis": basis})
                for knum, dfn in hits:
                    rows.append({"rule": rule, "tier": tier, "via": "EC " + e, "ko": knum,
                                 "definition": dfn, "basis": basis})
        for tier, pats in names.items():
            for p in pats:
                m = K[K.definition.str.contains(p, case=False, regex=True)]
                if m.empty:
                    rows.append({"rule": rule, "tier": tier, "via": "name /%s/" % p, "ko": "",
                                 "definition": "(no KO matches)", "basis": basis})
                for knum, dfn in zip(m.knum, m.definition):
                    rows.append({"rule": rule, "tier": tier, "via": "name /%s/" % p,
                                 "ko": knum, "definition": dfn, "basis": basis})
        if not (anchor or pathway or names):
            rows.append({"rule": rule, "tier": "none", "via": "", "ko": "",
                         "definition": "(no anchor curated)", "basis": basis})
    T = pd.DataFrame(rows)
    # a KO named as anchor is not also pathway for the same rule
    T["rank"] = T.tier.map({"anchor": 0, "pathway": 1, "none": 2})
    T = (T.sort_values(["rule", "rank", "ko"])
          .drop_duplicates(subset=["rule", "ko"], keep="first")
          .drop(columns="rank"))
    drop = [(r, k) in EXCLUDE for r, k in zip(T.rule, T.ko)]
    return T[[not x for x in drop]]


if __name__ == "__main__":
    K = read_ko_list(KO_LIST)
    T = resolve(K)
    T.to_csv(derived("rule_expected_kos.csv"), index=False)
    print("ko_list: %d KOs" % len(K))
    print("rules curated: %d (%d without an anchor)"
          % (len(RULES), sum(1 for a, _, n, _ in RULES.values() if not a and "anchor" not in n)))
    got = T[T.ko != ""]
    s = got.groupby(["rule", "tier"]).ko.nunique().unstack(fill_value=0)
    print("KOs per rule and tier:\n" + s.to_string())
    miss = T[(T.ko == "") & (T.tier != "none")]
    if len(miss):
        print("\nUNRESOLVED (fix the EC or add a name pattern):")
        print(miss[["rule", "tier", "via"]].to_string(index=False))
    print("\nwrote derived/rule_expected_kos.csv (%d rows)" % len(T))
