#!/usr/bin/env python3
"""Build the SHORT plasmid-project deck: results, the paper behind each claim, take-home.

usage: make_brief_deck.py [template.pptx] [out.pptx]

The template is Zian's USAL job-application talk. Its look is plain text boxes on a blank
layout (Calibri; ink 222222, grey 666666, claret 8A1C2E, band F2F2F2), so this script keeps the
template's title slide, edits its text, and draws every other slide with the template's own
geometry. What this deck does:
  - one result per slide: our numbers, then what is published, then the take-home line;
  - every statement about other work carries a citation from docs/brief_deck_references.csv.
    Each record was looked up in PubMed on 12 December 2026, its citation data come from NCBI,
    and at least its abstract was read for the statement it supports (listed in the table). The one exception is the
    epsSMASH preprint, which is not in PubMed and was read on bioRxiv;
  - the reference slide is written from the citations used, so the two cannot drift apart.

Numbers are checked against derived/ before anything is drawn: check_numbers() and
check_brief() below, and check_figures.py for every plotted value. Slide text avoids em and
en dashes; ranges use hyphens.

Run first: audit_size_control.py, make_figures.py, make_figures.R (R env rplots).
"""
import copy
import os
import re
import subprocess
import sys
from datetime import date

import pandas as pd
from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE, PP_ALIGN
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.oxml.ns import qn
from pptx.util import Inches, Pt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
D = os.path.join(ROOT, "derived")
TEMPLATE = (sys.argv[1] if len(sys.argv) > 1 else
            "/mnt/c/Users/ziana/Downloads/Job applications/Applications/"
            "USAL Salamanca Postdoc (Saati-Santamaria - Microbial Ecology)/InterviewTalk_ZianAsif_USAL.pptx")
FIG = os.path.join(ROOT, "figures")      # drawn by make_figures.py and make_figures.R; run them first

INK, GREY, CLARET = RGBColor(0x22, 0x22, 0x22), RGBColor(0x66, 0x66, 0x66), RGBColor(0x8A, 0x1C, 0x2E)
RULE, BAND = RGBColor(0xBF, 0xBF, 0xBF), RGBColor(0xF2, 0xF2, 0xF2)
NBSP = "\u00a0"


# ---------------------------------------------------------------- drawing helpers
def run_fmt(run, size, color, bold=False, italic=False):
    f = run.font
    f.name, f.size, f.bold, f.italic = "Calibri", Pt(size), bold, italic
    f.color.rgb = color


def tb(slide, x, y, w, h, paras, size=16, color=INK, bold=False, align=None, anchor=None,
       space_after=None, bullets=False):
    """A text box like the template's: no insets, wrap on, shape fits text.
    paras: a string, or a list of paragraphs; a paragraph is a string or a list of runs;
    a run is a string or (text, {size, color, bold, italic})."""
    s = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    tf = s.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.auto_size = MSO_AUTO_SIZE.SHAPE_TO_FIT_TEXT
    if anchor is not None:
        tf.vertical_anchor = anchor
    if isinstance(paras, str):
        paras = [paras]
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        if align is not None:
            p.alignment = align
        if space_after is not None and i < len(paras) - 1:
            p.space_after = Pt(space_after)
        if bullets:
            pPr = p._p.get_or_add_pPr()
            pPr.set("marL", str(Inches(0.24)))
            pPr.set("indent", str(-Inches(0.24)))
            etree.SubElement(pPr, qn("a:buFont")).set("typeface", "Arial")
            etree.SubElement(pPr, qn("a:buChar")).set("char", "•")
        for r in ([para] if isinstance(para, (str, tuple)) else para):
            text, o = (r, {}) if isinstance(r, str) else r
            text = re.sub(r"(\d) (?=\S)", lambda m: m.group(1) + NBSP, text)   # never split "10 kb"
            for k, piece in enumerate(text.split("*")):                         # *Genus* -> italic
                if not piece:
                    continue
                run = p.add_run()
                run.text = piece
                run_fmt(run, o.get("size", size), o.get("color", color), o.get("bold", bold),
                        o.get("italic", False) or k % 2 == 1)
    return s


def rect(slide, x, y, w, h, fill, shape=MSO_SHAPE.RECTANGLE, line=None):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
        s.line.width = Pt(1)
    s.shadow.inherit = False
    return s


def frame(prs, layout, eyebrow, title):
    s = prs.slides.add_slide(layout)
    for ph in list(s.placeholders):
        ph._element.getparent().remove(ph._element)
    tb(s, 0.62, 0.33, 12.1, 0.23, eyebrow, size=13, color=GREY)
    tb(s, 0.62, 0.58, 12.1, 0.6, title, size=28, bold=True)
    rect(s, 0.62, 1.27, 12.1, 0.022, CLARET)
    return s


_fig = [0]


def caption(slide, x, y, w, text):
    """Figure captions number themselves, in slide order."""
    _fig[0] += 1
    tb(slide, x, y, w, 0.19, [[("Figure %d.  " % _fig[0], {"color": INK, "bold": True}), text]], size=11, color=GREY)


def heading(slide, x, y, w, text, size=21):
    tb(slide, x, y, w, 0.38, text, size=size, bold=True)


def stat(slide, x, y, wnum, wlab, number, label, size_num=26, size_lab=17, h=0.72):
    tb(slide, x, y, wnum, h, number, size=size_num, bold=True, color=CLARET, anchor=MSO_ANCHOR.MIDDLE)
    tb(slide, x + wnum, y, wlab, h, label, size=size_lab, anchor=MSO_ANCHOR.MIDDLE)


def vrule(slide, x, y, h):
    rect(slide, x, y, 0.012, h, RULE)


def rule_table(slide, x, y, widths, header, rows, row_h=0.44, size=15, head_size=14, styles=None):
    """The template's tables: dark rules top and bottom, grey rules between rows."""
    W = sum(widths)
    rect(slide, x, y, W, 0.02, INK)
    cx = x
    for w, t in zip(widths, header):
        tb(slide, cx + 0.08, y + 0.06, w - 0.16, row_h - 0.1, t, size=head_size, bold=True,
           anchor=MSO_ANCHOR.MIDDLE)
        cx += w
    yy = y + row_h
    rect(slide, x, yy, W, 0.012, INK)
    for i, row in enumerate(rows):
        cx = x
        for j, (w, t) in enumerate(zip(widths, row)):
            st = (styles or {}).get((i, j), {}) if styles else {}
            tb(slide, cx + 0.08, yy, w - 0.16, row_h, [[(t, st)]] if isinstance(t, str) else [t],
               size=size, anchor=MSO_ANCHOR.MIDDLE)
            cx += w
        yy += row_h
        rect(slide, x, yy, W, 0.012 if i < len(rows) - 1 else 0.02, RULE if i < len(rows) - 1 else INK)
    return yy


_NS = ('xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" '
       'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"')
_IMG_SP = ('<p:sp %s><p:nvSpPr><p:cNvPr id="2" name="Slide Image Placeholder 1"/><p:cNvSpPr><a:spLocks noGrp="1" '
           'noRot="1" noChangeAspect="1"/></p:cNvSpPr><p:nvPr><p:ph type="sldImg" idx="2"/></p:nvPr></p:nvSpPr>'
           '<p:spPr/></p:sp>' % _NS)
_BODY_SP = ('<p:sp %s><p:nvSpPr><p:cNvPr id="3" name="Notes Placeholder 2"/><p:cNvSpPr><a:spLocks noGrp="1"/>'
            '</p:cNvSpPr><p:nvPr><p:ph type="body" sz="quarter" idx="3"/></p:nvPr></p:nvSpPr><p:spPr/><p:txBody>'
            '<a:bodyPr/><a:lstStyle/><a:p/></p:txBody></p:sp>' % _NS)


def figure(slide, name, x, y, w, alt):
    """Place figures/<name>.png at width w; returns its height in inches."""
    path = os.path.join(FIG, name + ".png")
    assert os.path.exists(path), "run scripts/make_figures.py first: missing " + path
    pic = slide.shapes.add_picture(path, Inches(x), Inches(y), width=Inches(w))
    pic._element.nvPicPr.cNvPr.set("descr", alt)
    return pic.height / 914400


def notes(slide, text):
    """The template's notes master has no placeholders (its own notes pages carry them),
    so a new slide's notes page gets the same two placeholders the template's pages use."""
    ns = slide.notes_slide
    if ns.notes_placeholder is None:
        tree = ns.shapes._spTree
        tree.append(etree.fromstring(_IMG_SP))
        tree.append(etree.fromstring(_BODY_SP))
    ns.notes_text_frame.text = text


def set_lines(shape, lines):
    """Replace a template text box's text line by line, keeping its formatting."""
    txBody = shape.text_frame._txBody
    ps = txBody.findall(qn("a:p"))
    for p in ps:
        for br in p.findall(qn("a:br")):
            p.remove(br)
        for r in p.findall(qn("a:r"))[1:]:
            p.remove(r)
    while len(txBody.findall(qn("a:p"))) < len(lines):
        txBody.append(copy.deepcopy(txBody.findall(qn("a:p"))[-1]))
    ps = txBody.findall(qn("a:p"))
    for p in ps[len(lines):]:
        txBody.remove(p)
    for p, line in zip(txBody.findall(qn("a:p")), lines):
        p.find(qn("a:r")).find(qn("a:t")).text = line


def by_name(slide, name):
    return next(s for s in slide.shapes if s.name == name)


# ---------------------------------------------------------------- data (run 2)
def load():
    c = pd.read_csv(os.path.join(D, "run2", "rcgc_counts_full.csv"))
    m = pd.read_csv(os.path.join(D, "mobsuite_typing.csv"))[["accession", "predicted_mobility"]]
    c = c.merge(m, on="accession", how="left")
    assert len(c) == 9168 and c.n_rcgc.sum() == 1507 and c.n_bgc.sum() == 1560

    bands = [(0, 10e3, "<10 kb"), (10e3, 50e3, "10-50 kb"), (50e3, 200e3, "50-200 kb"),
             (200e3, 1e6, "0.2-1 Mb"), (1e6, 1e12, ">1 Mb")]
    size = []
    for lo, hi, lab in bands:
        b = c[(c.size_bp >= lo) & (c.size_bp < hi)]
        size.append((lab, len(b), b.n_rcgc.sum(), b.n_bgc.sum(), b.n_rcgc.sum() / b.mb.sum(), b.n_bgc.sum() / b.mb.sum()))
    size = pd.DataFrame(size, columns=["band", "n", "rcgc", "bgc", "rcgc_mb", "bgc_mb"])
    assert size.n.iloc[0] == 2565 and size.rcgc.iloc[0] == 0 and size.bgc.iloc[0] == 34
    assert abs(size.rcgc_mb.iloc[4] - 3.23) < 0.005

    big = c[c.size_bp >= 50e3]
    o = big.groupby("order").agg(n=("accession", "size"), mb=("mb", "sum"), rcgc=("n_rcgc", "sum"), bgc=("n_bgc", "sum"))
    o = o[o.n >= 40]
    assert o.n.sum() == 3563
    o["rcgc_mb"], o["bgc_mb"] = o.rcgc / o.mb, o.bgc / o.mb
    o = o[(o.rcgc > 0) & (o.bgc > 0)].copy()          # the balance model's 13 orders
    o["ratio"] = o.rcgc_mb / o.bgc_mb
    o = o.sort_values("ratio", ascending=False)
    assert len(o) == 13 and abs(o.loc["Pseudomonadales", "rcgc_mb"] - 2.12) < 0.005

    mob = c.groupby("predicted_mobility").agg(mb=("mb", "sum"), rcgc=("n_rcgc", "sum"), bgc=("n_bgc", "sum"))
    mob = mob / mob.sum()
    assert abs(mob.loc["conjugative", "rcgc"] + mob.loc["mobilizable", "rcgc"] - 802 / 1507) < 1e-9

    sub = pd.read_csv(os.path.join(D, "run2", "substrate_profiles_by_order.csv"))

    hr = big[big.host_range_rs.notna() & big.ptu_rs.notna()].groupby("host_range_rs").ptu_rs.nunique()
    hr = hr.reindex(["I", "II", "III", "IV", "V", "VI"])
    assert hr.tolist() == [66, 42, 25, 8, 2, 2]

    s = pd.read_csv(os.path.join(D, "run2", "bigscape_stats.csv"))       # written by bigscape_families.py
    spread = s[s.section == "S2"].assign(outcome=s["item"].str.split(" c").str[0], cut=s["item"].str.split(" c").str[1])
    spread = spread[spread.cut == "0.30"].set_index("outcome")
    base = s[(s.section == "S2b") & s["item"].str.endswith(" c0.30 base")]
    spread["or"] = base.set_index(base["item"].str.split(" c").str[0])["or"]
    return size, o, mob, sub, hr, spread


def eps_numbers():
    """The EPS census of FINDINGS 12, from derived/eps/eps_counts.csv."""
    e = pd.read_csv(os.path.join(D, "eps", "eps_counts.csv"))
    e = e[e.n_eps_loose.notna()]
    big = e.size_bp > 1e6
    out = {"scored": len(e), "regions": int(e.n_eps_loose.sum()), "plasmids": int((e.n_eps_loose > 0).sum()),
           "strict": int(e.n_eps_strict.sum()), "n_big": int(big.sum()),
           "pct_big": 100 * e.loc[big, "n_eps_loose"].sum() / e.n_eps_loose.sum()}
    out["pct"] = 100 * out["plasmids"] / out["scored"]
    assert out["scored"] == 9168 and out["regions"] == 497 and out["plasmids"] == 305 and out["strict"] == 125
    assert out["n_big"] == 115 and round(out["pct_big"]) == 52
    return out


def check_size_control():
    """The size-control audit (derived/audit/size_control.csv) as the slides quote it."""
    z = pd.read_csv(os.path.join(D, "audit", "size_control.csv"))

    def is_(section, term, size, want, variant="all clusters"):
        q = z[(z.section == section) & (z.term == term) & (z.size_model == size) & (z.variant == variant)]
        assert len(q) == 1, (section, term, size)
        got = tuple(round(q.iloc[0][k], 2) for k in ("rr", "lo", "hi"))
        assert got == want, (section, term, size, got)
        return q.iloc[0]

    fwd, rev = "rCGC count ~ carries a BGC", "BGC count ~ carries an rCGC"
    assert is_("1 Q1", fwd, "deciles", (1.65, 1.23, 2.20)).n == 2966
    assert round(is_("1 Q1", fwd, "quadratic", (1.40, 1.00, 1.97)).p_max, 3) == 0.053
    is_("1 Q1", fwd, "spline6", (1.14, 0.82, 1.58), "shared DNA removed from both")
    is_("1 Q1", rev, "spline6", (0.88, 0.58, 1.35))
    q1 = z[(z.section == "1 Q1") & (z.term == fwd) & (z.variant == "all clusters")].sort_values("dqaic")
    assert len(q1) == 9 and (q1.p_max < 0.05).sum() == 4 and (q1.p_max.iloc[:2] >= 0.05).all()
    assert q1.size_model.iloc[-1] == "deciles" and round(q1.dqaic.iloc[-1]) == 169
    best = z[(z.section == "1 Q1") & (z.term == fwd) & z.variant.str.endswith("both") & (z.size_model != "deciles")]
    assert (best.p_max > 0.05).all()
    # orders, poles, spread: worst Holm over the three size models
    w = z[z.holm.notna() & z.section.str[0].isin(["4", "6"])].groupby(["section", "term"]).holm.agg(["max", "min", "size"])
    assert (w["size"] == 3).all()
    for o, want in [("Bacillales", 2.2e-5), ("Enterobacterales", 0.23), ("Lactobacillales", 0.20), ("Streptomycetales", 0.23)]:
        assert abs(w.loc[("4 Q2 rate", o), "max"] / want - 1) < 0.05, (o, w.loc[("4 Q2 rate", o), "max"])
    assert round(w.loc[("4 Q2 rate", "Lactobacillales"), "min"], 4) == 0.0011
    assert w.loc["4 Q2 balance"].loc[["Streptomycetales", "Bacillales", "Pseudomonadales"], "max"].max() < 0.029
    assert w.loc["4 Q2 poles", "max"].max() < 0.006
    assert round(w.loc[("6 Q6 spread (odds ratio)", "x_taxfam c0.30"), "max"], 3) == 0.034
    assert [round(w.loc[("6 Q6 spread (odds ratio)", k + " c0.30"), "max"], 2) for k in ("x_genus", "x_order")] == [0.14, 0.13]
    # mobility
    tr = z[z.section == "5 Q5 transfer region"].set_index("variant")
    assert [round(100 * x) for x in tr.share_explained.loc[["20 kb discounted", "30 kb discounted", "40 kb discounted"]]] == [28, 42, 57]
    assert round(tr.rr["30 kb discounted"], 2) == 0.85
    q5 = z[(z.section == "5 Q5") & (z.term == "conjugative")].p_max      # smallest of six tests, so Holm = 6p
    assert len(q5) == 3 and round(6 * q5.max(), 2) == 0.25
    # slide 22: every rCGC claim that holds in the full set also holds in both KofamScan-filtered sets
    def holds(suffix):
        t = pd.read_csv(os.path.join(D, "audit", "size_control%s.csv" % suffix))
        t = t[t.holm.notna() & ~t.section.str.startswith("7 ")].groupby(["section", "term"]).holm.max()
        return set(t[t < 0.05].index)
    full = holds("")
    assert len(full) == 13 and full <= holds("_run2_nocontra") and full <= holds("_run2_anchor")
    # EPS
    is_("2 Q7", "rCGC count ~ carries EPS", "deciles", (1.66, 1.26, 2.19), "all EPS calls")
    is_("2 Q7", "rCGC count ~ carries EPS", "quadratic", (1.24, 0.93, 1.65), "all EPS calls")
    above = "RR above / RR below 1 Mb"
    is_("3 interaction", "rCGC count ~ carries EPS, all", "deciles", (1.02, 0.54, 1.92), above)
    is_("3 interaction", "EPS count, all, mobilizable", "linear", (2.01, 1.10, 3.69), above)
    for o in ("Enterobacterales", "Bacillales"):
        q = z[(z.section == "7 Q7 EPS rate") & (z.term == o) & (z.variant == "all EPS calls")]
        assert len(q) == 3 and (q.holm < 0.05).all() and q.rr.between(0.09, 0.152).all(), o
    q = z[(z.section == "7 Q7 EPS mobility") & (z.term == "mobilizable")].groupby("variant").holm.max()
    assert q["all EPS calls"] > 0.05 > q["strict EPS calls"]
    # raw-data slides
    om = pd.read_csv(os.path.join(FIG, "fig_order_map.csv")).set_index("order")
    assert [(int(om.rcgc[o]), int(om.bgc[o])) for o in ("Pseudomonadales", "Bacillales", "Streptomycetales")] == [(38, 6), (23, 128), (15, 67)]
    near = om[om.bgc > 0].rcgc_per_mb / om[om.bgc > 0].bgc_per_mb
    assert len(om) == 17 and near.between(0.5, 2).sum() == 9
    c = pd.read_csv(os.path.join(D, "run2", "rcgc_counts_full.csv"))
    b = c[c.size_bp >= 50e3]
    assert (((b.n_rcgc > 0) & (b.n_bgc > 0)).sum(), ((b.n_rcgc > 0) & (b.n_bgc == 0)).sum(),
            ((b.n_rcgc == 0) & (b.n_bgc > 0)).sum()) == (389, 271, 437)


def check_numbers():
    """Statistics behind the slides, read back from derived/ and figures/. Checked number by number
    on 11 and 12 December 2026. A failed assert means the data moved: fix the slide text, not the
    assert."""
    rd = lambda *p: pd.read_csv(os.path.join(D, *p))
    c = rd("run2", "rcgc_counts_full.csv").merge(rd("mobsuite_typing.csv")[["accession", "predicted_mobility"]],
                                                 on="accession")
    tr = c.predicted_mobility.isin(["conjugative", "mobilizable"])
    assert c[tr].n_rcgc.sum() == 802 and round(100 * c[tr].mb.sum() / c.mb.sum()) == 58
    assert (c.n_rcgc > 0).sum() == 679
    assert round(100 * (c.size_bp < 50e3).mean()) == 57 and c[c.size_bp < 50e3].n_rcgc.sum() == 19
    mt = rd("plasmid_master_table_ptu.csv")
    assert len(mt) == 9183 and round(mt.size_bp.sum() / 1e6, 1) == 917.4
    assert round(100 * (mt[mt.order == "Rhizobiales"].n_bgc > 0).mean()) == 60
    k = rd("rcgc_kofam_support.csv")
    assert k.n_core.median() == 2 and round(100 * (k.n_core >= 2).mean()) == 78
    st = k.state.value_counts()
    assert st.sum() == 1715 and round(100 * st["supported"] / st.sum(), 1) == 78.5 \
        and round(100 * st["contradicted"] / st.sum(), 1) == 12.5
    assert (k.state == "supported").sum() == 1346
    con = k[k.state == "contradicted"].rule.value_counts()
    assert round(100 * con.iloc[:3].sum() / con.sum()) == 69
    assert set(con.index[:3]) == {"3-Oxoadipate", "D-Lysine_aminoadipate", "Catechol_ortho"}
    assert rd("run2_nocontra", "rcgc_counts_full.csv").n_rcgc.sum() == 1343
    r1 = rd("run1_rerun", "rcgc_counts_full.csv")[["accession", "n_rcgc"]]
    mm = c.merge(r1, on="accession", suffixes=("", "_1"))
    assert r1.n_rcgc.sum() == 1506 and (mm.n_rcgc != mm.n_rcgc_1).sum() == 3
    rk = rd("rule_kofam_support.csv")
    assert len(rk) == 49 and (rk.support == "supported").sum() == 30
    assert rk[rk.n_rcgc >= 20].n_rcgc.sum() == 1578 and rk.n_rcgc.sum() == 1784
    sub = rd("run2", "substrate_profiles_by_order.csv").set_index(["order", "category"]).share
    assert [round(100 * sub[x]) for x in [("Pseudomonadales", "Aromatic"), ("Lactobacillales", "Carbohydrate"),
                                          ("Rhizobiales", "Organic-acid")]] == [64, 81, 34]
    assert len(rd("run2", "rcgc_protoclusters.csv")) == 1802
    o = rd("run2", "order_models_clustered.csv").set_index(["model", "order"])
    for (mdl, term), rr, lo, hi in [(("B_contrast", "Pseudomonadales vs Bacillales"), 38.35, 9.2, 160.0),
                                    (("B_contrast", "Pseudomonadales vs Streptomycetales"), 41.38, 10.5, 162.6)]:
        r = o.loc[(mdl, term)]
        assert (round(r.rr, 2), round(r.lo_species, 1), round(r.hi_species, 1)) == (rr, lo, hi)
    assert round(o.loc[("B_rcgc_bgc_balance", "Pseudomonadales")].rr, 2) == 7.58
    assert round(o.loc[("A_rcgc_rate", "Pseudomonadales")].rr, 2) == 1.37
    nc = rd("run2_nocontra", "order_models_clustered.csv").set_index(["model", "order"]).rr
    assert [round(nc[("B_contrast", "Pseudomonadales vs %s" % x)]) for x in ("Bacillales", "Streptomycetales")] == [38, 43]
    mob = rd("run2", "mobility_models.csv").set_index(["model", "term"]).rr
    assert round(mob[("A rCGC", "conjugative")], 2) == 0.75 and round(mob[("A rCGC", "mobilizable")], 2) == 0.97
    bs = rd("run2", "bigscape_clusters.csv").type.value_counts()
    assert bs["rCGC"] == 1507 and bs["BGC"] == 1554
    audit = open(os.path.join(D, "audit", "audit_statistics.txt")).read()
    for pat in [r"Pseudomonadales vs Enterobacterales\s+7\.84\s+0\.0041\s+0\.0041",
                r"Streptomycetales\s+0\.18\s+5\.4e-10\s+6\.5e-09", r"x_taxfam c0\.30 base\s+6\.85\s+0\.0032\s+0\.034",
                r"rCGC ~ BGC  n=2966  carries >= 1 of the other type: RR 1\.65 \(1\.29-2\.11, species\)"]:
        assert re.search(pat, audit), pat
    check_size_control()
    e = rd("eps", "eps_counts.csv")
    rules = rd("eps", "eps_protoclusters.csv").groupby("accession").rule.apply(set)
    for name, want in [("psymb", (15, 15)), ("psyma", (15, 0))]:
        acc = e[e.plasmid_name.fillna("").str.strip().str.lower() == name].accession
        hit = sum(a in rules.index and any("uccinoglycan" in r for r in rules[a]) for a in acc)
        assert (len(acc), hit) == want, (name, len(acc), hit)


# ---------------------------------------------------------------- this deck
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(
    ROOT, "docs", "PlasmidProject_Brief_%s.pptx" % date.today().isoformat())
FOOTER = "Zian Asif  |  Universidad de Salamanca, plasmid project, short version"

# docs/brief_deck_references.csv: citation data as PubMed returns it, the statement each paper
# supports, and whether its abstract or its full text was read. REFS: label, reference, DOI, PMID, title.
_r = pd.read_csv(os.path.join(ROOT, "docs", "brief_deck_references.csv"), dtype=str, keep_default_na=False)
REFS = {r.key: (r.label, r.reference, r.doi, r.pmid, r.title, r.read) for r in _r.itertuples()}
_used, _on_slide = [], []


def ref(*keys):
    """The citation run for a slide, e.g. (Greated 2002); remembers what was cited."""
    for k in keys:
        if k not in _used:
            _used.append(k)
        if k not in _on_slide:
            _on_slide.append(k)
    return (" (" + "; ".join(REFS[k][0].replace(" ", NBSP) for k in keys) + ")", {"color": GREY})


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
        runs += [("  |  " if i else "") + REFS[k][0].replace(", preprint", "").replace(" ", NBSP) + "  ", (REFS[k][2], {})]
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
    assert len(b) == 15 and b.index.isin(proto).all()            # succinoglycan 15 of 15: see check_numbers()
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
    check_numbers()
    check_brief()
    chk = subprocess.run([sys.executable, os.path.join(HERE, "check_figures.py")], capture_output=True, text=True)
    assert chk.returncode == 0, "check_figures.py failed:\n" + chk.stdout[-3000:] + chk.stderr
    size, orders, mob, sub, hr, spread = load()
    eps = eps_numbers()
    f = spread.loc["x_taxfam"]
    assert (round(100 * f.rCGC), round(100 * f.BGC), round(f["or"], 2)) == (22, 7, 6.85)
    assert hr[["IV", "V", "VI"]].sum() == 12

    prs = Presentation(TEMPLATE)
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
    set_lines(by_name(title_s, "TextBox 2"), ["Short version, 12 December 2026"])
    set_lines(by_name(title_s, "TextBox 4"), ["What can plasmids break down?"])
    set_lines(by_name(title_s, "TextBox 5"), ["Catabolic gene clusters on 9,183 plasmids,",
                                                  "measured against the clusters that make things"])
    set_lines(by_name(title_s, "TextBox 6"), ["Zian Asif, PhD, with Dr. Zaki Saati-Santamaría, Universidad de Salamanca",
                                                  "Results, the papers behind them, and the take-home message"])
    t7 = by_name(title_s, "TextBox 7")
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
        rect(s, 0.62, y, W, 0.012 if i < 4 else 0.02, RULE if i < 4 else INK)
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
           [("38×", "higher rCGC:BGC ratio in Pseudomonadales than in Bacillales (CI" + NBSP + "9.2-160)"),
            ("41×", "higher than in Streptomycetales (CI" + NBSP + "10.5-163)")],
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
           [("1.40", "times the rCGC rate when a BGC is present (1.00-1.97, p" + NBSP + "0.053; size as a curve)"),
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
    rule_table(s, 0.62, 1.5, [2.95, 4.7, 1.4, 3.05], ["Finding", "Evidence", "Strength", "Limit to state"], [list(r) for r in rows],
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
            rect(s, 0.62, y - 0.04, 12.1, 0.012, RULE)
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
            paras += [REFS[k][1], [(REFS[k][2], {}), ("   PMID" + NBSP + REFS[k][3] if REFS[k][3] else "", {"color": GREY})]]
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
