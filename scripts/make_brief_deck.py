#!/usr/bin/env python3
"""Build the SHORT plasmid-project deck: results, the paper behind each claim, take-home.

usage: make_brief_deck.py [template.pptx] [out.pptx]

Same template, drawing helpers and number checks as make_progress_deck.py (the long deck,
kept as the backup). What is different here:
  - one result per slide: our numbers, then what is published, then the take-home line;
  - every statement about other work carries a citation from docs/brief_deck_references.csv.
    Each record was looked up in PubMed on 12 December 2026, its citation data come from NCBI,
    and at least its abstract was read for the statement it supports (listed in the table). The one exception is the
    epsSMASH preprint, which is not in PubMed and was read on bioRxiv;
  - the reference slide is written from the citations used, so the two cannot drift apart.

Numbers are checked against derived/ before anything is drawn: check_numbers() of the long
deck, check_brief() below, and check_figures.py for every plotted value.
"""
import os
import re
import subprocess
import sys
from datetime import date

import pandas as pd
from pptx import Presentation
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.util import Pt

import make_progress_deck as P
from make_progress_deck import BAND, CLARET, D, GREY, INK, frame, figure, caption, heading, notes, rect, stat, tb, vrule

OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    P.ROOT, "docs", "PlasmidProject_Brief_%s.pptx" % date.today().isoformat())
FOOTER = "Zian Asif  |  Universidad de Salamanca, plasmid project, short version"

# docs/brief_deck_references.csv: citation data as PubMed returns it, the statement each paper
# supports, and whether its abstract or its full text was read. REFS: label, reference, DOI, PMID, title.
_r = pd.read_csv(os.path.join(P.ROOT, "docs", "brief_deck_references.csv"), dtype=str, keep_default_na=False)
REFS = {r.key: (r.label, r.reference, r.doi, r.pmid, r.title, r.read) for r in _r.itertuples()}
_used, _on_slide = [], []


def ref(*keys):
    """The citation run for a slide, e.g. (Greated 2002); remembers what was cited."""
    for k in keys:
        if k not in _used:
            _used.append(k)
        if k not in _on_slide:
            _on_slide.append(k)
    return (" (" + "; ".join(REFS[k][0].replace(" ", P.NBSP) for k in keys) + ")", {"color": GREY})


def link_dois(shape):
    """Every run that is exactly a DOI becomes a link to doi.org."""
    for p in shape.text_frame.paragraphs:
        for r in p.runs:
            if r.text.startswith("10."):
                r.hyperlink.address = "https://doi.org/" + r.text


def grey_links(prs):
    """DOI links in the deck's grey instead of the theme's bright blue."""
    theme = prs.slide_master.part.part_related_by(RT.THEME)
    blob = theme.blob.decode("utf8")
    for tag in ("hlink", "folHlink"):
        blob, n = re.subn(r"<a:%s>.*?</a:%s>" % (tag, tag), '<a:%s><a:srgbClr val="666666"/></a:%s>' % (tag, tag), blob, flags=re.S)
        assert n == 1, tag
    theme._blob = blob.encode("utf8")


def cited(s, lead="", size=11):
    """The line under the take-home: the DOI of each paper cited on this slide."""
    runs = [lead] if lead else []
    for i, k in enumerate(_on_slide):
        runs += [("  |  " if i else "") + REFS[k][0].replace(", preprint", "").replace(" ", P.NBSP) + "  ", (REFS[k][2], {})]
    link_dois(tb(s, 0.62, 6.48, 12.1, 0.4, [runs], size=size, color=GREY))
    _on_slide.clear()


def take(s, text, size=18, lead="Take-home:"):
    rect(s, 0.62, 5.78, 12.1, 0.62, BAND)
    tb(s, 0.87, 5.78, 11.6, 0.62, [[(lead + "  ", {"bold": True, "color": CLARET}), text]], size=size, anchor=MSO_ANCHOR.MIDDLE)


def result(prs, blank, eyebrow, title, fig, w, alt, cap, stats, caveat, lit, home, note, home_size=18, wnum=1.2):
    """One result: figure left; our numbers, then the published work, right; take-home below."""
    s = frame(prs, blank, eyebrow, title)
    h = figure(s, fig, 0.62, 1.42, w, alt)
    caption(s, 0.62, min(1.42 + h + 0.06, 5.5), w, cap)
    x = 0.62 + w + 0.5
    W = 12.72 - x
    vrule(s, x - 0.25, 1.5, 4.0)
    y = 1.42
    heading(s, x, y, W, "We found", size=17)
    y += 0.36
    for number, label in stats:
        stat(s, x, y, wnum, W - wnum, number, label, size_num=22, size_lab=14, h=0.56)
        y += 0.6
    if caveat:
        tb(s, x, y + 0.02, W, 0.4, caveat, size=13, color=GREY)
        y += 0.5 if len(caveat) > 70 else 0.3
    y += 0.1
    heading(s, x, y, W, "Published work", size=17)
    tb(s, x, y + 0.36, W, 2.0, lit, size=14, bullets=True, space_after=4)
    take(s, home, home_size)
    cited(s)
    notes(s, note)
    return s


def check_brief():
    """The numbers only this deck quotes. A failed assert means the data moved: fix the slide."""
    rd = lambda *p: pd.read_csv(os.path.join(D, *p))
    c = rd("run2", "rcgc_counts_full.csv").set_index("accession")
    assert (c.n_bgc > 0).sum() == 1029 and (c.n_rcgc > 0).sum() == 679
    # known plasmids
    p, k = rd("run2", "rcgc_protoclusters.csv"), rd("rcgc_kofam_support.csv")
    w0 = k[k.accession == "NC_003350.1"].set_index("rule").state
    for acc, name, want in [("NC_003350.1", "pWW0", (1, 0)), ("NC_004808.2", "pSLA2-L", (0, 1)),
                            ("NC_010924.1", "pCER270", (0, 1)), ("NC_008383.1", "pRL8", (0, 0))]:
        r = c.loc[acc]
        assert r.plasmid_name == name and (r.n_rcgc, r.n_bgc) == want, (name, r.n_rcgc, r.n_bgc)
    assert w0["Catechol_meta"] == "supported" and w0["Naphthalene"] == "contradicted"
    assert round(c.bgc_pct["NC_004808.2"]) == 88 and c.NRPS["NC_010924.1"] == 1
    b = c[c.plasmid_name.fillna("").str.strip().str.lower() == "psymb"]
    proto = p[p.rule == "Protocatechuate_ortho"].accession
    assert len(b) == 15 and b.index.isin(proto).all()            # succinoglycan 15 of 15: long deck's check
    assert not any("omoserine" in r for r in p.rule.unique())
    # size
    assert len(c[c.size_bp < 10e3]) == 2565 and c[c.size_bp < 10e3].n_rcgc.sum() == 0
    big = c[c.size_bp > 1e6]
    assert len(big) == 115 and (big.n_rcgc > 0).sum() == 114
    # mobility
    m = rd("mobsuite_typing.csv").set_index("accession").predicted_mobility.reindex(c.index)
    assert [round(100 * (m == x).mean()) for x in ("conjugative", "mobilizable", "non-mobilizable")] == [25, 28, 47]
    assert (m[big.index] != "non-mobilizable").sum() == 74
    # sampling
    h = c[c.size_bp >= 50e3]
    assert round(100 * (h.order == "Enterobacterales").mean()) == 36
    # the KofamScan-filtered sets: worst Holm over the three size models
    for suffix, pole, fam in [("", 0.0275, 0.034), ("_run2_nocontra", 0.0155, 0.036), ("_run2_anchor", 0.0389, 0.047)]:
        z = rd("audit", "size_control%s.csv" % suffix)
        w = z[z.holm.notna()].groupby(["section", "term"]).holm.max()
        three = w.loc["4 Q2 balance"].loc[["Streptomycetales", "Bacillales", "Pseudomonadales"]].max()
        assert abs(three - pole) < 1e-4, (suffix, three)
        assert round(w[("6 Q6 spread (odds ratio)", "x_taxfam c0.30")], 3) == fam, suffix
    # conjugative plasmids, calls KofamScan confirms: 6 tests in the family, so 6p is the most Holm can give
    q = z[(z.section == "5 Q5") & (z.term == "conjugative")]
    assert len(q) == 3 and set(q.rr.round(2)) == {0.63} and round(6 * q.p_max.max(), 3) == 0.043
    e = z[(z.section == "2 Q7") & (z.variant == "all EPS calls")].set_index("size_model")
    assert (round(e.rr["quadratic"], 2), round(e.p_max["quadratic"], 3), round(e.p_max["linear"], 2)) == (1.52, 0.040, 0.12)


def main():
    P.check_numbers()
    check_brief()
    chk = subprocess.run([sys.executable, os.path.join(P.HERE, "check_figures.py")], capture_output=True, text=True)
    assert chk.returncode == 0, "check_figures.py failed:\n" + chk.stdout[-3000:] + chk.stderr
    size, orders, mob, sub, hr, spread = P.load()
    eps = P.eps_numbers()
    f = spread.loc["x_taxfam"]
    assert (round(100 * f.rCGC), round(100 * f.BGC), round(f["or"], 2)) == (22, 7, 6.85)
    assert hr[["IV", "V", "VI"]].sum() == 12

    prs = Presentation(P.TEMPLATE)
    slides = list(prs.slides)
    assert len(slides) == 19, "unexpected template"
    grey_links(prs)
    blank, title_s = slides[2].slide_layout, slides[0]
    sldIdLst = prs.slides._sldIdLst
    for i, sid in enumerate(list(sldIdLst)):
        if i:
            prs.part.drop_rel(sid.rId)
            sldIdLst.remove(sid)

    # 1. title
    P.set_lines(P.by_name(title_s, "TextBox 2"), ["Short version, 12 December 2026"])
    P.set_lines(P.by_name(title_s, "TextBox 4"), ["What can plasmids break down?"])
    P.set_lines(P.by_name(title_s, "TextBox 5"), ["Catabolic gene clusters on 9,183 plasmids,",
                                                  "measured against the clusters that make things"])
    P.set_lines(P.by_name(title_s, "TextBox 6"), ["Zian Asif, PhD, with Dr. Zaki Saati-Santamaría, Universidad de Salamanca",
                                                  "Results, the papers behind them, and the take-home message"])
    t7 = P.by_name(title_s, "TextBox 7")
    t7._element.getparent().remove(t7._element)
    notes(title_s, "The short version of the progress report. The full deck, PlasmidProject_ProgressReport_2026-12-12.pptx, "
                   "is the backup for questions on methods and statistics.")

    # 2. question and method
    s = frame(prs, blank, "Question and method", "What plasmids make is mapped; what they break down is not")
    heading(s, 0.62, 1.5, 5.6, "Why ask", size=20)
    tb(s, 0.62, 1.98, 5.6, 3.5, [
        ["Roots feed soil bacteria, and what each microbe can eat helps decide who grows there", ref("Zhalnina")],
        ["The clusters that make things (BGCs) are already mapped on 9,183 plasmids", ref("Saati")],
        ["rhizoSMASH now finds clusters that break down root exudates (rCGCs)", ref("Li")],
        ["We found no paper in PubMed that runs it across plasmids"]], size=17, bullets=True, space_after=9)
    vrule(s, 6.55, 1.5, 3.95)
    heading(s, 6.9, 1.5, 5.8, "What we did", size=20)
    steps = [("Genes", ["Prokka, same plasmids", ref("Seemann")]),
             ("rCGCs", ["rhizoSMASH", ref("Li")]),
             ("BGCs", ["the 2023 calls, from antiSMASH 6", ref("Blin")]),
             ("Enzyme check", ["KofamScan", ref("Aramaki")]),
             ("Families", ["BiG-SCAPE", ref("Navarro")]),
             ("Mobility", ["MOB-suite", ref("Robertson")]),
             ("EPS clusters", ["epsSMASH", ref("Daugberg")]),
             ("Statistics", ["rates at equal plasmid size, clustered by plasmid taxonomic unit, PTU", ref("Redondo")])]
    for i, (a, b) in enumerate(steps):
        y = 1.95 + i * 0.4
        h = 0.36 if i < 7 else 0.85
        tb(s, 6.9, y, 1.55, h, a, size=16, bold=True, anchor=MSO_ANCHOR.TOP)
        tb(s, 8.45, y, 4.27, h, [b], size=16, anchor=MSO_ANCHOR.TOP)
    take(s, "1,507 catabolic clusters on 679 plasmids, next to 1,560 biosynthetic clusters on 1,029", lead="What came out:")
    cited(s, size=10)
    notes(s, "Zaki's 2023 paper mapped what plasmids can make. We ask what they can break down, on the same plasmids and the "
             "same genes. rhizoSMASH has 59 rules for root-exudate compounds. A PubMed search on 11 December found two papers "
             "on rhizoSMASH, and neither looks at plasmids; bioRxiv and Google Scholar were not searched. 9,168 of the 9,183 "
             "plasmids have genes and could be scored.")

    # 3. known plasmids
    s = frame(prs, blank, "Does the method work?", "Four of five known plasmids come out as published")
    rows = [
        [["pWW0, *Pseudomonas putida*"], ["toluene and xylene breakdown genes", ref("Greated")], "1 rCGC (aromatics), no BGC", "match"],
        [["pSLA2-L, *Streptomyces rochei*"], ["three quarters of it is for secondary metabolism", ref("Mochizuki")], "no rCGC, 1 BGC region over 88% of it", "match"],
        [["pCER270, *Bacillus cereus*"], ["NRPS genes for the toxin cereulide", ref("Kalbhenn")], "no rCGC, 1 BGC, type NRPS", "match"],
        [["pSymB, *Sinorhizobium meliloti*"], ["protocatechuate use, polysaccharides", ref("Finan")], "both, on all 15 copies in the set", "match"],
        [["pRL8, *Rhizobium leguminosarum*"], ["homoserine use, from pea root exudate", ref("Vanderlinde")], "no rCGC: the tool has no homoserine rule", "missed"]]
    widths = [3.2, 4.45, 3.45, 1.0]
    W, y, rh = sum(widths), 1.5, 0.72
    rect(s, 0.62, y, W, 0.02, INK)
    x = 0.62
    for w, t in zip(widths, ["Plasmid", "What is published", "What we find", ""]):
        tb(s, x + 0.08, y + 0.05, w - 0.16, 0.36, t, size=14, bold=True, anchor=MSO_ANCHOR.MIDDLE)
        x += w
    y += 0.46
    rect(s, 0.62, y, W, 0.012, INK)
    for i, row in enumerate(rows):
        x = 0.62
        for j, (w, t) in enumerate(zip(widths, row)):
            o = {"bold": True, "color": (CLARET if t == "missed" else INK)} if j == 3 else {}
            tb(s, x + 0.08, y, w - 0.16, rh, [[(t, o)]] if isinstance(t, str) else [t], size=15, bold=(j == 0),
               anchor=MSO_ANCHOR.MIDDLE)
            x += w
        y += rh
        rect(s, 0.62, y, W, 0.012 if i < 4 else 0.02, P.RULE if i < 4 else INK)
    take(s, "the calls fit known biology; breakdown of anything outside the tool's 59 rules goes uncounted")
    cited(s)
    notes(s, "These five plasmids are in our set and are described in papers we cite, so they are examples, not a random sample. "
             "The KofamScan check also behaves: on pWW0 it supports the catechol call and rejects the naphthalene call, and pWW0 "
             "is a toluene and xylene plasmid. The miss is useful. Vanderlinde and colleagues showed that pRL8 carries a "
             "homoserine cluster that pea exudate switches on. rhizoSMASH 0.3.1 has no rule for homoserine, so we do not see it.")

    # 4. size
    result(prs, blank, "Result 1: size", "Catabolic clusters sit on large plasmids", "fig_carriage_by_size", 6.9,
           "Top: number of plasmids per size group. Bottom: share of plasmids with an rCGC, a BGC or an EPS cluster, rising steeply with size",
           "This study, 9,168 plasmids. Bars: 95% CI, bootstrap over host species.",
           [("0", "rCGCs on the 2,565 plasmids under 10 kb"), ("99%", "of plasmids over 1 Mb carry one (114 of 115)")], None,
           [["Metabolic genes per plasmid rise with plasmid length, most of all on large plasmids", ref("Maddamsetti")],
            ["Larger genomes are richer in genes for secondary metabolism", ref("Konstantinidis")],
            ["Large extra replicons widen the range of niches a species can use", ref("diCenzo")]],
           "size comes first, so we compare rates at equal plasmid size",
           "Below about 100 kb few plasmids carry either type of cluster. Above 1 Mb almost all carry both. This agrees with the "
           "scaling Maddamsetti and colleagues found for metabolic genes on 12,006 plasmids. It also means any two traits that "
           "rise with size will look linked unless size is controlled well.", wnum=0.95)

    # 5. poles
    result(prs, blank, "Result 2: lineage", "The balance depends on the host: two opposite poles", "fig_order_map", 6.9,
           "Scatter: rCGCs per Mb against BGCs per Mb for 17 orders; Pseudomonadales far above the line, Bacillales and Streptomycetales far below",
           "This study, raw rates, plasmids ≥ 50 kb, orders with ≥ 40 plasmids. Circle area: DNA scanned.",
           [("38×", "higher rCGC:BGC ratio in Pseudomonadales than in Bacillales (CI" + P.NBSP + "9.2-160)"),
            ("41×", "higher than in Streptomycetales (CI" + P.NBSP + "10.5-163)")],
           "At equal size. The *Pseudomonas* end comes from few BGCs (6 on 143 plasmids), not from extra rCGCs.",
           [["pWW0 of *Pseudomonas putida* is the best studied catabolic plasmid", ref("Greated")],
            ["Giant linear *Streptomyces* plasmids carry antibiotic clusters", ref("Kinashi")],
            ["Emetic *Bacillus cereus* makes its toxin from a megaplasmid cluster", ref("Ehling")]],
           "single plasmids pointed this way; across whole orders, at equal size, the contrast holds",
           "The numbers on the right are ratios of ratios: rCGCs to BGCs in one order against the other, at equal plasmid size. "
           "The figure shows the raw rates, with no model. Both ends hold with size as a line, a curve and a spline, and "
           "in both KofamScan-filtered sets. Say clearly that the Pseudomonas end is driven by a lack of BGCs; its rCGC rate is "
           "ordinary (1.37 against Rhizobiales, not significant).", wnum=0.95)

    # 6. substrates
    result(prs, blank, "Result 3: substrates", "Each lineage carries its own substrates", "fig_substrate_matrix", 7.2,
           "Dot matrix: share of each order's rule hits by substrate class",
           "This study, orders with ≥ 30 rule hits; 1,802 hits in total.",
           [("64%", "of Pseudomonadales hits are for aromatics"), ("81%", "of Lactobacillales hits are for carbohydrates"),
            ("34%", "of Rhizobiales hits are for organic acids")], None,
           [["Genes that degrade xenobiotics often sit on mobile elements, plasmids included", ref("Nojiri")],
            ["Dairy *Lactococcus* plasmids carry lactose genes", ref("Mastrigt")],
            ["*S. meliloti* without pSymA and pSymB loses 55 of 74 carbon sources", ref("diCenzo")]],
           "what plasmids break down follows the host lineage, not only life at the root",
           "Three clear signatures, and each fits published work on single species. Two of them, aromatics in Pseudomonadales and "
           "sugars in Lactobacillales, have nothing specific to do with roots, although rhizoSMASH was built for root exudates. "
           "So a rhizosphere reading has to be made rule by rule.", wnum=0.85)

    # 7. families
    result(prs, blank, "Result 4: families", "Catabolic families cross lineages more often than BGC families", "fig_family_spread", 6.9,
           "Dot plot: share of rCGCs and BGCs whose family spans two or more species, genera, families, orders or MOB clusters, at three cutoffs",
           "This study, BiG-SCAPE families at three similarity cutoffs; 1,507 rCGCs, 1,554 BGCs.",
           [("22% vs 7%", "of rCGCs vs BGCs are in families that span bacterial families"),
            ("6.85", "odds ratio, Holm p 0.034; all five units hold at cutoff 0.50")], None,
           [["New catabolic pathways are pieced together from related and distant hosts", ref("Top")],
            ["Some BGC families occur only on plasmids shared by close relatives", ref("Saati")],
            ["BGC diversity varies less within a genus than at higher ranks", ref("Gavriilidou")]],
           "this fits catabolic genes travelling further, but similar genes are not proof of transfer",
           "BiG-SCAPE groups similar clusters. At the strict cutoff, 22% of rCGCs but 7% of BGCs sit in a family that spans more "
           "than one bacterial family. The result holds in both KofamScan-filtered sets, but only just (Holm p 0.036 and 0.047). "
           "A family that spans lineages may also be a conserved housekeeping enzyme, so transfer needs phylogenetic evidence. "
           "A rerun with BiG-SCAPE 2.0 is planned.", wnum=1.45)

    # 8. link
    result(prs, blank, "Result 5: breaking down vs making", "No robust link between the two cluster types", "fig_size_ladder", 7.1,
           "Forest plot: rate ratios under nine ways of controlling size; the link falls from 1.65 to about 1.4, and to about 1.14 without shared DNA",
           "This study, one test under nine size controls. Red: our first version, now withdrawn.",
           [("1.40", "times the rCGC rate when a BGC is present (1.00-1.97, p" + P.NBSP + "0.053; size as a curve)"),
            ("1.14", "after removing DNA that both clusters share (0.82-1.58)")], None,
           [["Both rise with size: metabolic genes with plasmid length", ref("Maddamsetti"),
             ", secondary metabolism with genome size", ref("Konstantinidis")],
            ["Against us: soil *Streptomyces* that strongly inhibit rivals use fewer resources", ref("Schlatter"),
             ". That is whole strains in the lab, not clusters on plasmids"]],
           "At equal plasmid size and within genus, we found no robust association between catabolic and biosynthetic gene cluster "
           "content, and no evidence of a trade-off, although modest effects in either direction cannot be excluded.",
           "We first reported a 1.65-fold link. It came from controlling plasmid size in ten coarse groups. With better size "
           "control it drops to about 1.4 and is no longer robust, and without DNA that is counted in both clusters it is about "
           "1.14. The reverse test gives 0.88 (0.58-1.35). Do not say 'no trade-off': Schlatter and Kinkel found one in whole "
           "Streptomyces strains, and our interval cannot rule out a small effect.", home_size=14, wnum=0.95)

    # 9. mobility
    result(prs, blank, "Result 6: mobility", "Plasmids predicted to transfer carry no more rCGCs than the rest", "fig_mobility_share", 6.75,
           "Top: share of plasmids, DNA, BGCs and rCGCs by mobility class. Bottom: the conjugative rate ratio as transfer DNA is discounted",
           "This study, MOB-suite classes. Panel b: plasmids ≥ 50 kb, widest 95% CI.",
           [("53%", "of rCGCs are on plasmids predicted to transfer, which hold 58% of the DNA"),
            ("0.75", "rCGC rate on conjugative plasmids (Holm p 0.25, not significant)")],
           "Counting only calls that KofamScan confirms: 0.63 (Holm p 0.043). Fewer rCGCs on conjugative plasmids is possible.",
           [["About one plasmid in four can conjugate on its own", ref("Coluzzi"), "; 25% of ours are predicted to"],
            ["Transfer does happen: conjugating pRL8 into *Agrobacterium* let it use homoserine", ref("Vanderlinde")],
            ["Many plasmids move with borrowed machinery, so 53% may be too low", ref("Ares")]],
           "mobility is predicted from genes, not measured; plasmids predicted to transfer are not enriched in rCGCs",
           "MOB-suite predicts mobility from gene content: a relaxase plus mating-pair genes is called conjugative, a relaxase or an "
           "oriT match alone mobilizable, neither non-mobilizable. No transfer was measured, and non-mobilizable does not mean a "
           "plasmid cannot move. Just over half of plasmid rCGCs sit on plasmids predicted to transfer, slightly less than their share of the DNA. The lower "
           "rate on conjugative plasmids does not survive Holm, and 30 kb of transfer genes would explain 42% of it. In the "
           "strictest call set, where KofamScan confirms the defining enzyme, the rate is 0.63 and does pass (Holm 0.043 at most), "
           "but that set also loses real calls KofamScan cannot score, and after discounting 30 kb of transfer genes p is 0.056. "
           "Either way the direction is fewer, never more. Our mobility "
           "classes match published surveys: Smillie 2010 also found about half of plasmids non-mobilizable (47% here) and a "
           "quarter conjugative. One difference: Smillie reports that most very large plasmids are non-mobilizable, while "
           "MOB-suite calls 74 of our 115 plasmids over 1 Mb transferable (Smillie C, et al., doi:10.1128/MMBR.00020-10, PMID 20805406).", wnum=0.95)

    # 10. EPS
    result(prs, blank, "Result 7: exopolysaccharides", "EPS clusters are rare, and half sit on megaplasmids", "fig_eps_size", 7.0,
           "Left: share of plasmids, DNA and each cluster type on the 115 plasmids over 1 Mb. Right: the link between EPS and rCGCs under five size models",
           "This study, epsSMASH on 9,168 plasmids. Panel b: filled if p < 0.05.",
           [("%d" % eps["regions"], "EPS clusters, on %.1f%% of plasmids" % eps["pct"]),
            ("%d%%" % round(eps["pct_big"]), "of them on the %d plasmids over 1 Mb" % eps["n_big"])],
           "No robust link to rCGCs: 1.24 with size as a curve (0.93-1.65).",
           [["14% of pSymB is devoted to polysaccharide synthesis", ref("Finan")],
            ["*S. meliloti* needs succinoglycan to infect alfalfa", ref("Cheng"), "; we find it on all 15 pSymB and no pSymA"],
            ["Most bacterial genomes carry EPS clusters", ref("Daugberg"), "; few plasmids do"]],
           "few plasmids carry EPS clusters, and their link to rCGCs does not survive better size control",
           "epsSMASH is a beta version described in a preprint, so this is a census and not a headline result. The control works: "
           "succinoglycan is found on every pSymB and on no pSymA. The link between EPS and rCGCs looked significant with coarse "
           "size groups and disappears with better size control, the same problem as in result 5. With only KofamScan-confirmed "
           "rCGCs it is 1.52 and reaches p 0.040 with a curve, but not with a line (p 0.12), so it still fails our rule.", wnum=0.85)

    # 11. how sure
    s = frame(prs, blank, "How sure are we?", "What is solid, what is moderate, and what we cannot say")
    rows = [("Clusters rise with size", "none under 10 kb; on 99% of plasmids over 1 Mb", "Solid", "so rates are size-adjusted"),
            ("Two lineage poles", "three size models, three call sets; Holm p < 0.04", "Solid", "*Pseudomonas* end rests on 6 BGCs"),
            ("Substrates follow lineage", "aromatic, sugar, organic acid shares differ by order", "Solid", "judge rhizosphere traits rule by rule"),
            ("Families cross lineages", "Holm p 0.034; 0.036 and 0.047 after KofamScan filters", "Moderate", "similar genes, not proven transfer"),
            ("No robust rCGC-BGC link", "nine size controls, both directions", "Moderate", "modest effects not excluded"),
            ("No mobility enrichment", "53% of rCGCs vs 58% of the DNA", "Negative", "mobility is predicted, not tested"),
            ("Spread across hosts", "only 12 plasmid lineages with a broad host range", "Not testable", "needs more plasmids")]
    st = {(i, 0): {"bold": True} for i in range(7)}
    st.update({(i, 2): {"bold": True, "color": CLARET} for i in range(7)})
    P.rule_table(s, 0.62, 1.5, [2.95, 4.7, 1.4, 3.05], ["Finding", "Evidence", "Strength", "Limit to state"], [list(r) for r in rows],
                 row_h=0.515, size=14, head_size=14, styles=st)
    rect(s, 0.62, 5.78, 12.1, 0.62, BAND)
    tb(s, 0.87, 5.78, 11.6, 0.62, [[("Known bias:  ", {"bold": True, "color": CLARET}), "Enterobacterales supply 36% of our plasmids ≥ 50 kb, "
        "and 83 of the 276 PTUs known in 2020", ref("Redondo")],
       [("Enzyme check:  ", {"bold": True, "color": CLARET}), "KofamScan", ref("Aramaki"), " supports 78.5% of rule calls and contradicts 12.5%"]],
       size=14, anchor=MSO_ANCHOR.MIDDLE)
    cited(s)
    notes(s, "Strongest first. A result counts as holding only if it survives Holm correction with plasmid size as a line, a curve and "
             "a spline. KofamScan is an independent enzyme check: it supports 1,346 of 1,715 rule calls and contradicts 12.5%. The "
             "poles and the family result hold when the contradicted calls are removed and when only calls with the anchor enzyme "
             "are kept. Host range is a limit of the data: only 12 independent plasmid lineages range across orders or wider. The "
             "bias towards Enterobacterales is in the public databases; Redondo-Salvo 2020 found 83 of its 276 PTUs there.")

    # 12. take-home
    s = frame(prs, blank, "Take-home message", "What to remember")
    rect(s, 0.62, 1.5, 12.1, 1.18, BAND)
    tb(s, 0.92, 1.5, 11.5, 1.18, [["Catabolic clusters rise with plasmid size, and their type follows the host lineage."],
                                 [("We found no robust link to what a plasmid makes, or to whether it is predicted to transfer.", {"color": CLARET})]],
       size=23, bold=True, anchor=MSO_ANCHOR.MIDDLE)
    rows = [("Two opposite poles", ["*Pseudomonas* plasmids lean catabolic, *Bacillus* and *Streptomyces* biosynthetic, as single plasmids suggested",
                                    ref("Greated", "Kinashi", "Ehling")]),
            ("Substrates follow the host", ["Aromatics, sugars and organic acids each mark a lineage, in line with published cases",
                                            ref("Nojiri", "Mastrigt", "diCenzo")]),
            ("Families cross lineages", ["Catabolic families do so more often than BGC families, in line with pathways pieced together from "
                                                  "distant hosts", ref("Top"), ". Transfer is not proven"]),
            ("Next", ["Plasmids from long-read metagenomes to test host range; a BiG-SCAPE 2.0 rerun of the family result"])]
    for i, (a, b) in enumerate(rows):
        y = 2.9 + i * 0.83
        tb(s, 0.72, y, 3.7, 0.75, a, size=19, bold=True, color=(GREY if a == "Next" else INK), anchor=MSO_ANCHOR.MIDDLE)
        tb(s, 4.5, y, 8.2, 0.75, [b], size=16, anchor=MSO_ANCHOR.MIDDLE)
        if i:
            rect(s, 0.62, y - 0.04, 12.1, 0.012, P.RULE)
    cited(s)
    notes(s, "If people remember one sentence, it is the one in the band: size and lineage, not mobility and not what the plasmid "
             "makes. The wording is careful on purpose. 'No robust link' is not the same as 'no link', and crossing lineages is not "
             "the same as transfer.")

    # 13. references
    n_pm = sum(REFS[k][3] != "" for k in _used)
    s = frame(prs, blank, "References", "%d papers cited: %d found in PubMed, %d preprint" % (len(_used), n_pm, len(_used) - n_pm))
    keys = sorted(_used, key=lambda k: REFS[k][1].replace("*", "").lower())
    half = (len(keys) + 1) // 2
    for col, part in enumerate((keys[:half], keys[half:])):
        paras = []
        for k in part:
            paras += [REFS[k][1], [(REFS[k][2], {}), ("   PMID" + P.NBSP + REFS[k][3] if REFS[k][3] else "", {"color": GREY})]]
        box = tb(s, 0.62 + col * 6.15, 1.42, 5.95, 5.4, paras, size=10)
        for i, p in enumerate(box.text_frame.paragraphs):
            p.space_after = Pt(0 if i % 2 == 0 else 3.5)
        link_dois(box)
    full = [REFS[k][0] for k in keys if REFS[k][5] == "full text"]
    part = [REFS[k][0] for k in keys if "passages" in REFS[k][5]]
    notes(s, "Source: PubMed, 12 December 2026, citation data from NCBI. The epsSMASH preprint is on bioRxiv and not in PubMed. "
             "Read in full: " + ", ".join(full) + ". Abstract and the relevant passages: " + ", ".join(part) + ". "
             "For the others, the abstract only. The statement each paper supports is in "
             "docs/brief_deck_references.csv. Full titles:\n" +
             "\n".join("%s: %s. doi:%s" % (REFS[k][0], REFS[k][4], REFS[k][2]) for k in keys))
    unused = set(REFS) - set(_used)
    assert unused <= {"Smillie"}, unused          # Smillie 2010 is cited in the notes of the mobility slide only

    prs.part.rename_slide_parts([sid.rId for sid in sldIdLst])
    allsl = list(prs.slides)
    N = len(allsl)
    for k, sl in enumerate(allsl[1:], start=2):
        tb(sl, 0.62, 7.07, 8.0, 0.19, FOOTER, size=11, color=GREY)
        tb(sl, 11.71, 7.07, 1.0, 0.19, "%d / %d" % (k, N), size=11, color=GREY, align=PP_ALIGN.RIGHT)
    cp = prs.core_properties
    cp.title = "What can plasmids break down? Short version"
    cp.author = "Zian Asif"
    cp.subject = "Plasmid rCGC project, 12 December 2026"
    prs.save(OUT)
    print("wrote %s: %d slides, %d papers cited" % (OUT, N, len(_used)))


if __name__ == "__main__":
    main()
