import re
import sys
from pathlib import Path

from lxml import etree
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.opc.package import Part
from pptx.opc.packuri import PackURI
from pptx.oxml.ns import qn
from pptx.util import Emu, Inches, Pt

import omml
import importlib

FIG = Path(__file__).parent / "fig"
OUT = sys.argv[1] if len(sys.argv) > 1 else "deck.pptx"
SLIDES = importlib.import_module(sys.argv[2] if len(sys.argv) > 2 else "content").SLIDES
FONT = "CMU Bright"
E = lambda v: int(Inches(v))

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
theme = prs.slide_master.part.part_related_by(RT.THEME)
tx = theme.blob.decode()
tx = re.sub(r'(<a:(?:major|minor)Font>\s*<a:latin typeface=")[^"]*"', rf'\1{FONT}"', tx)
theme._blob = tx.encode()
BLANK = prs.slide_layouts[6]


class Ids:
    def __init__(self):
        self.n = 100

    def __call__(self):
        self.n += 1
        return self.n


def parse_runs(s, sz):
    items = []
    for k, part in enumerate(re.split(r"\*\*(.+?)\*\*", s)):
        for seg in omml.parse_inline(part):
            if seg[0] == "t":
                items.append(("t", seg[1], {"b": True} if k % 2 else {}))
            else:
                items.append(seg)
    return items


def build_paras(lines, sz, math=True, first_gap=0):
    out = []
    for k, ln in enumerate(lines):
        gap = 0 if k == 0 else None
        if ln.startswith("## "):
            out.append(omml.para(parse_runs("**" + ln[3:] + "**", sz), "inline", sz, space_before=first_gap if k == 0 else 900, space_after=200, math=math))
        elif ln.startswith("$$"):
            out.append(omml.para(ln[2:].strip(), "display", sz + 100, "ctr", 500, 500, math=math))
        elif ln.startswith("- "):
            p = omml.para(parse_runs(ln[2:], sz), "inline", sz, space_before=150, indent=228600, math=math)
            p = p.replace("<a:buNone/>", f'<a:buFont typeface="{FONT}"/><a:buChar char="–"/>').replace(
                'marL="228600"', 'marL="228600" indent="-228600"')
            out.append(p)
        elif ln.startswith("~ "):
            out.append(omml.para(parse_runs(ln[2:], sz - 200), "inline", sz - 200, space_before=300, math=math))
        else:
            out.append(omml.para(parse_runs(ln, sz), "inline", sz, space_before=0 if k == 0 else 300, math=math))
    return out


def has_math(lines):
    return any("$" in ln for ln in lines)


def textbox(slide, ids, name, x, y, w, h, lines, sz=1400, anchor="t"):
    pm = build_paras(lines, sz, True)
    pp = build_paras(lines, sz, False)
    root = etree.fromstring(omml.sp_xml(ids(), name, E(x), E(y), E(w), E(h), pm, pp, anchor, has_math(lines)))
    slide.shapes._spTree.append(root[0])


def hairline(slide, x1, y1, x2, y2, w=0.5):
    ln = slide.shapes.add_connector(1, Inches(x1), Inches(y1), Inches(x2), Inches(y2))
    ln.line.color.rgb = RGBColor(0, 0, 0)
    ln.line.width = Pt(w)
    return ln


def picture(slide, name, x, y, w):
    png, svg = FIG / f"{name}.png", FIG / f"{name}.svg"
    pic = slide.shapes.add_picture(str(png), Inches(x), Inches(y), width=Inches(w))
    pic.name = f"Figure {name}"
    part = Part(PackURI(f"/ppt/media/fig_{name}_{id(pic)}.svg"), "image/svg+xml", prs.part.package, svg.read_bytes())
    rid = slide.part.relate_to(part, RT.IMAGE)
    blip = pic._element.find(".//" + qn("a:blip"))
    blip.append(etree.fromstring(
        '<a:extLst xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:ext uri="{96DAC541-7B7A-43D3-8B79-37D633B846F1}">'
        '<asvg:svgBlip xmlns:asvg="http://schemas.microsoft.com/office/drawing/2016/SVG/main" '
        f'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" r:embed="{rid}"/></a:ext></a:extLst>'))
    return pic


def table(slide, x, y, w, rows, widths, sz=11):
    nr, nc = len(rows), len(rows[0])
    shp = slide.shapes.add_table(nr, nc, Inches(x), Inches(y), Inches(w), Inches(0.3 * nr))
    tbl = shp.table
    tblpr = tbl._tbl.tblPr
    for a in ("firstRow", "bandRow"):
        tblpr.set(a, "0")
    sid = tblpr.find(qn("a:tableStyleId"))
    if sid is None:
        sid = etree.SubElement(tblpr, qn("a:tableStyleId"))
    sid.text = "{2D5ABB26-0587-4C30-8999-92F81FD0307C}"
    for k, cw in enumerate(widths):
        tbl.columns[k].width = Inches(cw)
    for r, row in enumerate(rows):
        tbl.rows[r].height = Inches(0.28)
        for c, val in enumerate(row):
            cell = tbl.cell(r, c)
            cell.margin_left = cell.margin_right = Inches(0.06)
            cell.margin_top = cell.margin_bottom = Inches(0.035)
            tf = cell.text_frame
            tf.word_wrap = True
            p = tf.paragraphs[0]
            for k, piece in enumerate(re.split(r"_\{([^}]*)\}", val)):
                if not piece:
                    continue
                run = p.add_run()
                run.text = piece
                run.font.size = Pt(sz)
                run.font.bold = r == 0
                run.font.name = FONT
                run.font.color.rgb = RGBColor(0, 0, 0)
                if k % 2:
                    run.font._rPr.set("baseline", "-25000")
            tcpr = cell._tc.get_or_add_tcPr()
            for side in ("a:lnL", "a:lnR", "a:lnT", "a:lnB"):
                wd = 0
                if side == "a:lnT" and r == 0:
                    wd = 9525
                if side == "a:lnB" and r in (0, nr - 1):
                    wd = 6350 if r == 0 else 9525
                if side == "a:lnB" and 0 < r < nr - 1:
                    wd = 0
                ln = etree.SubElement(tcpr, qn(side), w=str(wd))
                if wd:
                    sf = etree.SubElement(ln, qn("a:solidFill"))
                    etree.SubElement(sf, qn("a:srgbClr"), val="000000")
                else:
                    etree.SubElement(ln, qn("a:noFill"))
            etree.SubElement(tcpr, qn("a:noFill"))
    return shp


def notes(slide, text):
    if text:
        slide.notes_slide.notes_text_frame.text = text


def footer(slide, ids, n, section):
    textbox(slide, ids, "Slide number", 11.8, 7.02, 1.0, 0.25, [f"~ {n}"], 1200)
    sp = slide.shapes._spTree[-1]
    for p in sp.iter(qn("a:pPr")):
        p.set("algn", "r")


def title_slide(s, d, n):
    ids = Ids()
    textbox(s, ids, "Title", 0.8, 1.7, 7.4, 1.8, [d["title"]], 3600, "b")
    textbox(s, ids, "Subtitle", 0.8, 3.75, 7.0, 1.4, [d["subtitle"]], 1600)
    textbox(s, ids, "Author", 0.8, 5.6, 7.0, 0.8, d["author"], 1400)
    picture(s, d["fig"], 8.5, 1.9, 4.3)


def divider(s, d, n):
    ids = Ids()
    textbox(s, ids, "Section number", 0.8, 2.0, 3.0, 1.0, [d["num"]], 4800, "b")
    textbox(s, ids, "Title", 0.8, 3.1, 11.5, 0.9, [d["title"]], 3600)
    if d.get("summary"):
        textbox(s, ids, "Summary", 0.8, 4.2, 9.0, 1.6, [d["summary"]], 1600)
    footer(s, ids, n, "")


def content(s, d, n):
    ids = Ids()
    textbox(s, ids, "Section", 0.55, 0.28, 10, 0.25, [f"~ {d['section']}"], 1300)
    textbox(s, ids, "Title", 0.55, 0.55, 12.2, 0.6, [d["title"]], 2600)
    side = d.get("fig") or d.get("side")
    fw = d.get("fw", 3.75)
    mw = 12.2 - fw - 0.5 if side else 12.2
    xd = 0.55 + mw + 0.25
    y = 1.4
    if d.get("body"):
        textbox(s, ids, "Body", 0.55, y, mw, d.get("body_h", 5.5), d["body"], d.get("sz", 1400))
    if d.get("table"):
        table(s, 0.55, d.get("table_y", 1.45), mw, d["table"], d["widths"], d.get("tsz", 11))
    if side:
        hairline(s, xd, 1.45, xd, 6.85)
        if d.get("fig"):
            from PIL import Image
            im = Image.open(FIG / f"{d['fig']}.png")
            fh = fw * im.height / im.width
            picture(s, d["fig"], xd + 0.25, 1.45, fw)
            if d.get("caption"):
                textbox(s, ids, "Caption", xd + 0.25, 1.6 + fh, fw, 6.85 - (1.6 + fh), d["caption"], 1200)
        else:
            textbox(s, ids, "Sidebar", xd + 0.25, 1.45, fw, 5.4, d["side"], d.get("side_sz", 1300))
    footer(s, ids, n, d.get("foot", ""))


def all_math():
    out = []
    for d in SLIDES:
        for key in ("body", "caption", "side"):
            for ln in d.get(key) or []:
                if ln.startswith("$$"):
                    out.append(ln[2:].strip())
                else:
                    out += re.findall(r"\$(.+?)\$", ln)
    return out


omml.convert(all_math())
KIND = {"title": title_slide, "divider": divider, "content": content}
for n, d in enumerate(SLIDES, 1):
    s = prs.slides.add_slide(BLANK)
    KIND[d["kind"]](s, d, n)
    notes(s, d.get("notes"))
prs.core_properties.title = "Layer-2D PM2.5 model"
prs.core_properties.author = "Nhooja Roy"
prs.save(OUT)
print("slides", len(SLIDES))
