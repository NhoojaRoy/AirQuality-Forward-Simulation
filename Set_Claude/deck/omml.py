import re
import subprocess
import tempfile
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape

M = "http://schemas.openxmlformats.org/officeDocument/2006/math"
A14 = "http://schemas.microsoft.com/office/drawing/2010/main"
MC = "http://schemas.openxmlformats.org/markup-compatibility/2006"
NS = ('xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
      'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
      'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main"')

_cache = {}


def prep(t):
    return re.sub(r"\{\\rm\s+([^}]*)\}", r"{\\mathrm{\1}}", t)


def convert(texs):
    todo = [t for t in dict.fromkeys(texs) if t not in _cache]
    if not todo:
        return
    with tempfile.TemporaryDirectory() as d:
        md = Path(d) / "e.md"
        md.write_text("\n\n".join(f"$${prep(t)}$$" for t in todo))
        subprocess.run(["pandoc", str(md), "-f", "markdown+tex_math_dollars", "-o", str(Path(d) / "e.docx")], check=True)
        xml = zipfile.ZipFile(Path(d) / "e.docx").read("word/document.xml").decode()
    maths = re.findall(r"<m:oMath>.*?</m:oMath>", xml, re.S)
    if len(maths) != len(todo):
        if len(todo) == 1:
            raise ValueError(f"pandoc failed on: {todo[0]}")
        for t in todo:
            convert([t])
        return
    for t, m in zip(todo, maths):
        _cache[t] = m


def _rpr(sty, sz, color):
    if sty == "nor":
        return (f'<a:rPr lang="en-US" sz="{sz}"><a:solidFill><a:srgbClr val="{color}"/></a:solidFill>'
                '<a:latin typeface="CMU Bright"/><a:cs typeface="CMU Bright"/></a:rPr>')
    b = ' b="1"' if sty in ("b", "bi") else ""
    i = ' i="1"' if sty in (None, "i", "bi") else ""
    return (f'<a:rPr lang="en-US"{b}{i} sz="{sz}"><a:solidFill><a:srgbClr val="{color}"/></a:solidFill>'
            '<a:latin typeface="Cambria Math" panose="02040503050406030204" pitchFamily="18" charset="0"/>'
            '<a:cs typeface="Cambria Math"/></a:rPr>')


def omath(tex, sz=1400, color="000000"):
    convert([tex])
    m = _cache[tex]

    def fix(run):
        body = run.group(1)
        sty = re.search(r'<m:sty m:val="(\w+)"', body)
        sty = sty.group(1) if sty else None
        if "<m:nor" in body:
            sty = "nor"
        mrpr = re.search(r"<m:rPr>.*?</m:rPr>", body, re.S)
        mt = re.search(r"<m:t[^>]*>.*?</m:t>", body, re.S).group(0)
        return f"<m:r>{mrpr.group(0) if mrpr else ''}{_rpr(sty, sz, color)}{mt}</m:r>"

    m = re.sub(r"<m:r>(.*?)</m:r>", fix, m, flags=re.S)
    m = re.sub(r"<m:ctrlPr\s*/>", "", m)
    ctrl = _rpr(None, sz, color)
    for tag in ("fPr", "naryPr", "accPr", "barPr", "dPr", "sSubPr", "sSupPr", "sSubSupPr", "radPr", "limLowPr",
                "limUppPr", "funcPr", "eqArrPr", "mPr", "groupChrPr", "borderBoxPr", "boxPr", "sPrePr"):
        m = re.sub(rf"<m:{tag}>(.*?)</m:{tag}>", lambda g: f"<m:{tag}>{g.group(1)}<m:ctrlPr>{ctrl}</m:ctrlPr></m:{tag}>", m, flags=re.S)
        m = re.sub(rf"<m:{tag}\s*/>", f"<m:{tag}><m:ctrlPr>{ctrl}</m:ctrlPr></m:{tag}>", m)
    return m


def plain(tex):
    s = re.sub(r"\\(mathbf|vec|overline|mathrm|text|operatorname|bar|hat|tilde|boldsymbol)\s*", "", tex)
    s = re.sub(r"\\([A-Za-z]+)", lambda g: GREEK.get(g.group(1), g.group(1)), s)
    return re.sub(r"[{}]", "", s).replace("\\,", " ").replace("\\;", " ").replace("\\!", "").replace("\\", "")


GREEK = dict(alpha="α", beta="β", gamma="γ", delta="δ", Delta="Δ", epsilon="ε", varepsilon="ε", theta="θ",
             lambda_="λ", lambda_x="λ", mu="μ", nu="ν", pi="π", rho="ρ", sigma="σ", tau="τ", phi="φ", varphi="φ",
             Phi="Φ", psi="ψ", Omega="Ω", omega="ω", partial="∂", nabla="∇", int="∫", sum="Σ", cdot="·",
             le="≤", ge="≥", leq="≤", geq="≥", infty="∞", to="→", times="×", approx="≈", in_="∈", neq="≠",
             Gamma="Γ", kappa="κ", eta="η", xi="ξ", chi="χ", zeta="ζ", ell="ℓ", lambda__="λ")
GREEK["lambda"] = "λ"
GREEK["in"] = "∈"


def run_xml(text, sz=1400, b=False, i=False, color="000000", font=None):
    f = f'<a:latin typeface="{font}"/>' if font else ""
    return (f'<a:r><a:rPr lang="en-US" sz="{sz}"{" b=\"1\"" if b else ""}{" i=\"1\"" if i else ""} dirty="0">'
            f'<a:solidFill><a:srgbClr val="{color}"/></a:solidFill>{f}</a:rPr><a:t>{escape(text)}</a:t></a:r>')


def parse_inline(s):
    out, pos = [], 0
    for mt in re.finditer(r"\$(.+?)\$", s):
        if mt.start() > pos:
            out.append(("t", s[pos:mt.start()]))
        out.append(("m", mt.group(1)))
        pos = mt.end()
    if pos < len(s):
        out.append(("t", s[pos:]))
    return out


def para(items, kind, sz, algn="l", space_before=0, space_after=0, indent=0, line=None, math=True):
    ppr = (f'<a:pPr algn="{algn}"' + (f' marL="{indent}"' if indent else "") + ">"
           + (f'<a:lnSpc><a:spcPct val="{line}"/></a:lnSpc>' if line else "")
           + f'<a:spcBef><a:spcPts val="{space_before}"/></a:spcBef><a:spcAft><a:spcPts val="{space_after}"/></a:spcAft>'
           + "<a:buNone/></a:pPr>")
    end = f'<a:endParaRPr lang="en-US" sz="{sz}" dirty="0"/>'
    if kind == "display":
        if not math:
            return f"<a:p>{ppr}{run_xml(plain(items), sz)}{end}</a:p>"
        jc = {"l": "left", "ctr": "centerGroup", "r": "right"}[algn]
        return (f'<a:p>{ppr}<a14:m><m:oMathPara xmlns:m="{M}"><m:oMathParaPr><m:jc m:val="{jc}"/></m:oMathParaPr>'
                f"{omath(items, sz)}</m:oMathPara></a14:m>{end}</a:p>")
    body = ""
    for seg in items:
        k, v = seg[0], seg[1]
        opts = seg[2] if len(seg) > 2 else {}
        if k == "t":
            body += run_xml(v, sz, **opts)
        elif math:
            body += f'<a14:m><m:oMath xmlns:m="{M}">{omath(v, sz)[len("<m:oMath>"):]}</a14:m>'
        else:
            body += run_xml(plain(v), sz, i=True)
    return f"<a:p>{ppr}{body}{end}</a:p>"


def sp_xml(sid, name, x, y, w, h, paras_math, paras_plain, anchor="t", has_math=True):
    def sp(paras):
        return (f'<p:sp><p:nvSpPr><p:cNvPr id="{sid}" name="{escape(name)}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
                f'<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm>'
                '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/></p:spPr>'
                f'<p:txBody><a:bodyPr wrap="square" lIns="0" tIns="0" rIns="0" bIns="0" anchor="{anchor}"><a:noAutofit/></a:bodyPr>'
                f'<a:lstStyle/>{"".join(paras)}</p:txBody></p:sp>')
    if not has_math:
        return f"<root {NS}>{sp(paras_plain)}</root>"
    return (f'<root {NS}><mc:AlternateContent xmlns:mc="{MC}"><mc:Choice xmlns:a14="{A14}" Requires="a14">'
            f"{sp(paras_math)}</mc:Choice><mc:Fallback>{sp(paras_plain)}</mc:Fallback></mc:AlternateContent></root>")
