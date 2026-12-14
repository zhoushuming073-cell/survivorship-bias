"""
Build rendered academic PDF (paper-v3/manuscript-v3.pdf) from editable source
paper-v3/manuscript-v3.md using Python markdown + balanced LaTeX-to-HTML typography
+ WeasyPrint (Noto Serif/Sans CJK SC).

Usage:
    PYTHONPATH=. python3 paper-v3/build_paper_v3_pdf.py
"""

from __future__ import annotations

import re
from pathlib import Path

import markdown
import weasyprint

from paper.build_paper_pdf import CSS as BASE_CSS, _tex_to_html_math

# Run BEFORE _tex_to_html_math so \left is stripped BEFORE \le matches it, and
# commands immediately followed by '_' or '^' (e.g. \xi_{i,t}, \nu_i, \lim_{\theta})
# match cleanly without relying on \b (since '_' is a regex word char!).
EXTRA_PRE_REPLACEMENTS = [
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
    (r"\\mathrm\{Binomial\}", "Binomial"),
    (r"\\mathrm\{Uniform\}", "Uniform"),
    (r"\\mathrm\{vol\}", "vol"),
    (r"\\mathrm\{ctrl\}", "ctrl"),
    (r"\\mathrm\{crit\}", "crit"),
    (r"\\mathrm\{tan\}", "tan"),
    (r"\\mathrm\{digamma\}", "digamma"),
    (r"\\mathrm\{ep\}", "ep"),
    (r"\\mathrm\{sub\}", "sub"),
    (r"\\mathrm\{truth\}", "truth"),
    (r"\\mathrm\{cal\}", "cal"),
    (r"\\mathrm\{drift\}", "drift"),
    (r"\\mathrm\{IVOL\}", "IVOL"),
    (r"\\mathrm\{EW\}", "EW"),
    (r"\\mathrm\{L-REV\}", "L-REV"),
    (r"\\mathrm\{LO-REV\}", "LO-REV"),
    (r"\\mathrm\{Vol\}", "Vol"),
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
    (r"\\square(?![A-Za-z])", "□"),
    (r"\\iff(?![A-Za-z])", "⇔"),
    (r"\\Rightarrow(?![A-Za-z])", "⇒"),
    (r"\\pi(?![A-Za-z])", "π"),
    (r"\\Theta(?![A-Za-z])", "Θ"),
    (r"\\setminus(?![A-Za-z])", "∖"),
]


def _tex_to_html_v3(expr: str) -> str:
    s = expr.strip()
    s = re.sub(r"\\begin\{aligned\}|\\end\{aligned\}", "", s)
    s = s.replace(r"\\", "<br/>")
    s = s.replace("&=", " = ").replace("&", " ")
    for pat, rep in EXTRA_PRE_REPLACEMENTS:
        s = re.sub(pat, rep, s)
    out = _tex_to_html_math(s)
    # Handle any remaining single-symbol Unicode subscripts/superscripts like _τ, _θ, ^∞
    out = re.sub(r"_([τθγξνρ∞])", r"<sub>\1</sub>", out)
    out = re.sub(r"\^([τθγξνρ∞])", r"<sup>\1</sup>", out)
    return out


def render_markdown_to_pdf(md_path: Path, pdf_path: Path) -> None:
    raw = md_path.read_text(encoding="utf-8")
    placeholders: dict[str, str] = {}
    counter = [0]

    def _stash(html_snippet: str) -> str:
        key = f"ZZMATHPLACEHOLDER{counter[0]}ZZ"
        counter[0] += 1
        placeholders[key] = html_snippet
        return key

    def _disp_rep(m: re.Match) -> str:
        return "\n\n" + _stash(f'<div class="math-block">{_tex_to_html_v3(m.group(1))}</div>') + "\n\n"

    def _inl_rep(m: re.Match) -> str:
        return _stash(f'<span class="math-inline">{_tex_to_html_v3(m.group(1))}</span>')

    text = re.sub(r"\$\$(.*?)\$\$", _disp_rep, raw, flags=re.DOTALL)
    text = re.sub(r"(?<!\\)\$([^\$\n]+?)(?<!\\)\$", _inl_rep, text)
    text = text.replace(r"\$", "$")

    html_body = markdown.markdown(text, extensions=["tables", "fenced_code", "toc"])
    for key, val in placeholders.items():
        html_body = html_body.replace(key, val)

    # Assert zero raw LaTeX backslashes or '≤ft' artifacts leaked into HTML!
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

    v3_css = BASE_CSS.replace(
        "事后选池对动态量化策略的有限样本交互偏差：双穿零消失律、多头迁移与行业实证审计",
        "事后赢家筛选、有限样本相界与量化策略失真：精确理论与实证评估",
    )

    full_html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<title>事后赢家筛选、有限样本相界与量化策略失真：精确理论与实证评估</title>
<style>
{v3_css}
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
    font-size: 7.9pt;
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
    print(f"[PDF V3] Built {pdf_path} ({pdf_path.stat().st_size:,} bytes) — 0 raw LaTeX leaks!")


def main() -> None:
    root = Path(__file__).resolve().parents[1]
    render_markdown_to_pdf(root / "paper-v3" / "manuscript-v3.md", root / "paper-v3" / "manuscript-v3.pdf")


if __name__ == "__main__":
    main()
