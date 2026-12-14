"""
Build rendered academic PDF (paper-v4/manuscript-v4.pdf) from editable source
paper-v4/manuscript-v4.md using Python markdown + balanced LaTeX-to-HTML typography
+ WeasyPrint (Noto Serif/Sans CJK SC).

Enforces:
  1. Zero raw LaTeX command leaks (`\\command`, `≤ft`, etc.)
  2. Zero internal review/ticket/PR jargon in the publication manuscript!

Usage:
    PYTHONPATH=. python3 paper-v4/build_paper_v4_pdf.py
"""

from __future__ import annotations

import re
from pathlib import Path

import markdown
import weasyprint

from paper.build_paper_pdf import CSS as BASE_CSS, _tex_to_html_math

EXTRA_PRE_REPLACEMENTS = [
    (r"\\leftrightarrow(?![A-Za-z])", "↔"),
    (r"\\left\.", ""),
    (r"\\right\.", ""),
    (r"\\\|", "‖"),
    (r"\\left", ""),
    (r"\\right", ""),
    (r"\\Bigl", ""),
    (r"\\Bigr", ""),
    (r"\\bigl", ""),
    (r"\\bigr", ""),
    (r"\\Big\|", " | "),
    (r"\\big\|", " | "),
    (r"\\Big", ""),
    (r"\\big", ""),
    (r"\\#", "#"),
    (r"\\tag\{([^}]*)\}", r"  (\1)"),
    (r"\\boldsymbol\{\\xi\}", "<b>ξ</b>"),
    (r"\\bar\{\\mathbf\{r\}\}", "<b>r̄</b>"),
    (r"\\mathbf\{r\}", "<b>r</b>"),
    (r"\\mathbf\{x\}", "<b>x</b>"),
    (r"\\mathbf\{M\}", "<b>M</b>"),
    (r"\\mathbf\{p\}", "<b>p</b>"),
    (r"\\mathbb\{I\}", "𝟙"),
    (r"\\mathbb\{P\}", "ℙ"),
    (r"\\mathbb\{E\}", "𝔼"),
    (r"\\mathbb\{R\}", "ℝ"),
    (r"\\mathrm\{Binomial\}", "Binomial"),
    (r"\\mathrm\{Hypergeom\}", "Hypergeom"),
    (r"\\mathrm\{Uniform\}", "Uniform"),
    (r"\\mathrm\{sgn\}", "sgn"),
    (r"\\mathrm\{top\}", "top"),
    (r"\\mathrm\{bottom\}", "bottom"),
    (r"\\mathrm\{vol\}", "vol"),
    (r"\\mathrm\{ctrl\}", "ctrl"),
    (r"\\mathrm\{crit\}", "crit"),
    (r"\\mathrm\{tan\}", "tan"),
    (r"\\mathrm\{sep\}", "sep"),
    (r"\\mathrm\{idio\}", "idio"),
    (r"\\mathrm\{mkt\}", "mkt"),
    (r"\\mathrm\{ep\}", "ep"),
    (r"\\mathrm\{sub\}", "sub"),
    (r"\\mathrm\{truth\}", "truth"),
    (r"\\mathrm\{cal\}", "cal"),
    (r"\\mathrm\{drift\}", "drift"),
    (r"\\mathrm\{IVOL\}", "IVOL"),
    (r"\\mathrm\{EW\}", "EW"),
    (r"\\mathrm\{L-MOM\}", "L-MOM"),
    (r"\\mathrm\{LO-MOM\}", "LO-MOM"),
    (r"\\mathrm\{LO-REV\}", "LO-REV"),
    (r"\\mathrm\{L-REV\}", "L-REV"),
    (r"\\mathrm\{Vol\}", "Vol"),
    (r"\\mathrm\{Var\}", "Var"),
    (r"\\mathrm\{Cov\}", "Cov"),
    (r"\\mathrm\{SD\}", "SD"),
    (r"\\arcsin(?![A-Za-z])", "arcsin"),
    (r"\\gtrless(?![A-Za-z])", "≷"),
    (r"\\ll(?![A-Za-z])", "≪"),
    (r"\\gg(?![A-Za-z])", "≫"),
    (r"\\lim(?![A-Za-z])", "lim"),
    (r"\\sup(?![A-Za-z])", "sup"),
    (r"\\inf(?![A-Za-z])", "inf"),
    (r"\\max(?![A-Za-z])", "max"),
    (r"\\min(?![A-Za-z])", "min"),
    (r"\\xi(?![A-Za-z])", "ξ"),
    (r"\\nu(?![A-Za-z])", "ν"),
    (r"\\rho(?![A-Za-z])", "ρ"),
    (r"\\beta(?![A-Za-z])", "β"),
    (r"\\delta(?![A-Za-z])", "δ"),
    (r"\\varepsilon(?![A-Za-z])", "ε"),
    (r"\\epsilon(?![A-Za-z])", "ε"),
    (r"\\square(?![A-Za-z])", "□"),
    (r"\\iff(?![A-Za-z])", "⇔"),
    (r"\\Rightarrow(?![A-Za-z])", "⇒"),
    (r"\\pi(?![A-Za-z])", "π"),
    (r"\\Theta(?![A-Za-z])", "Θ"),
    (r"\\setminus(?![A-Za-z])", "∖"),
    (r"\\stackrel\{\\text\{([^}]*)\}\}\{\\sim\}", r" ~<sup>\1</sup> "),
    (r"\\text\{([^}]*)\}", r"\1"),
    (r"\\mathrm\{([^}]*)\}", r"\1"),
    (r"\\mathcal\{N\}", "𝒩"),
    (r"\\tfrac(?![A-Za-z])", r"\\frac"),
    (r"\\varphi(?![A-Za-z])", "φ"),
    (r"\\implies(?![A-Za-z])", "⇒"),
    (r"\\Longrightarrow(?![A-Za-z])", "⇒"),
    (r"\\lfloor(?![A-Za-z])", "⌊"),
    (r"\\rfloor(?![A-Za-z])", "⌋"),
    (r"\\dots(?![A-Za-z])", "…"),
    (r"\\ldots(?![A-Za-z])", "…"),
    (r"\\equiv(?![A-Za-z])", "≡"),
    (r"\\propto(?![A-Za-z])", "∝"),
    (r"\\binom\{([^}]*)\}\{([^}]*)\}", r"C(\1, \2)"),
    (r"\\ln(?![A-Za-z])", "ln"),
    (r"\\exp(?![A-Za-z])", "exp"),
    (r"_\+", "<sub>+</sub>"),
]

FORBIDDEN_MANUSCRIPT_PATTERNS = [
    r"\bPR\s*#?\d+\b",
    r"\bR[1-7]\b",
    r"审稿人",
    r"复审",
    r"一审",
    r"二审",
    r"工单",
    r"大修",
    r"彻底解决",
    r"完美闭合",
    r"全面修复",
]


def _tex_to_html_v4(expr: str) -> str:
    s = expr.strip()
    s = re.sub(r"\\begin\{aligned\}|\\end\{aligned\}", "", s)
    s = s.replace(r"\\", "<br/>")
    s = s.replace("&=", " = ").replace("&", " ")
    for pat, rep in EXTRA_PRE_REPLACEMENTS:
        s = re.sub(pat, rep, s)
    out = _tex_to_html_math(s)
    out = re.sub(r"_([τθγξνρβδε∞])", r"<sub>\1</sub>", out)
    out = re.sub(r"\^([τθγξνρβδε∞])", r"<sup>\1</sup>", out)
    return out


def render_markdown_to_pdf(md_path: Path, pdf_path: Path) -> None:
    raw = md_path.read_text(encoding="utf-8")

    # Enforce strict clean academic prose (zero PR/referee/ticket/hype jargon!)
    for pat in FORBIDDEN_MANUSCRIPT_PATTERNS:
        hit = re.search(pat, raw)
        if hit:
            raise ValueError(f"Forbidden internal/hype phrase in manuscript-v4.md: {hit.group(0)!r} (pattern={pat})")

    placeholders: dict[str, str] = {}
    counter = [0]

    def _stash(html_snippet: str) -> str:
        key = f"ZZMATHPLACEHOLDER{counter[0]}ZZ"
        counter[0] += 1
        placeholders[key] = html_snippet
        return key

    def _disp_rep(m: re.Match) -> str:
        return "\n\n" + _stash(f'<div class="math-block">{_tex_to_html_v4(m.group(1))}</div>') + "\n\n"

    def _inl_rep(m: re.Match) -> str:
        return _stash(f'<span class="math-inline">{_tex_to_html_v4(m.group(1))}</span>')

    text = re.sub(r"\$\$(.*?)\$\$", _disp_rep, raw, flags=re.DOTALL)
    text = re.sub(r"(?<!\\)\$([^\$\n]+?)(?<!\\)\$", _inl_rep, text)
    text = text.replace(r"\$", "$")

    html_body = markdown.markdown(text, extensions=["tables", "fenced_code", "toc"])
    for key, val in placeholders.items():
        html_body = html_body.replace(key, val)

    raw_leaks = re.findall(r"(?:\\[A-Za-z#]+|≤ft)", html_body)
    if raw_leaks:
        raise ValueError(f"Raw LaTeX leak detected in PDF HTML: {raw_leaks[:10]}")

    base_dir = md_path.parent.resolve()

    def _abs_img(m: re.Match) -> str:
        src = m.group(1)
        if src.startswith(("http://", "https://", "file://", "/")):
            return m.group(0)
        abs_p = (base_dir / src).resolve()
        return f'src="file://{abs_p}"'

    html_body = re.sub(r'src="([^"]+)"', _abs_img, html_body)

    v4_css = BASE_CSS.replace(
        "事后选池对动态量化策略的有限样本交互偏差：双穿零消失律、多头迁移与行业实证审计",
        "事后赢家筛选、一般 K 有限样本相界与量化策略失真：精确理论与可复现行业实证",
    )

    full_html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<title>事后赢家筛选、一般 K 有限样本相界与量化策略失真：精确理论与可复现行业实证</title>
<style>
{v4_css}
.math-block {{
    margin: 0.65em 0;
    padding: 0.45em 0.8em;
    background: #fafafa;
    border-left: 2.5px solid #2b4c7e;
    font-family: "Noto Serif CJK SC", "DejaVu Serif", Georgia, serif;
    font-size: 9.4pt;
    text-align: center;
    line-height: 1.55;
    page-break-inside: avoid;
}}
.math-inline {{
    font-family: "Noto Serif CJK SC", "DejaVu Serif", Georgia, serif;
}}
img {{
    max-width: 98%;
    height: auto;
    display: block;
    margin: 0.6em auto;
    page-break-inside: avoid;
}}
table {{
    font-size: 7.8pt;
    page-break-inside: auto;
}}
tr {{
    page-break-inside: avoid;
}}
</style>
</head>
<body>
{html_body}
</body>
</html>"""

    weasyprint.HTML(string=full_html, base_url=str(base_dir)).write_pdf(str(pdf_path))
    print(f"[PDF V4] Built {pdf_path} ({pdf_path.stat().st_size:,} bytes) — 0 raw LaTeX leaks & 0 internal jargon!")


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    render_markdown_to_pdf(root / "paper-v4" / "manuscript-v4.md", root / "paper-v4" / "manuscript-v4.pdf")


if __name__ == "__main__":
    main()
