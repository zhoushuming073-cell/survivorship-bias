"""
Build rendered academic PDF (paper/manuscript.pdf) from editable source paper/manuscript.md
using Python markdown + clean LaTeX-to-HTML math typography + WeasyPrint (Noto Serif/Sans CJK SC).

Usage:
    PYTHONPATH=. python3 paper/build_paper_pdf.py
"""

from __future__ import annotations

import re
from pathlib import Path
import markdown
import weasyprint


LATEX_SYMBOLS = [
    (r"\\mathbb\{E\}", "𝔼"),
    (r"\\mathbb\{P\}", "ℙ"),
    (r"\\mathbb\{R\}", "ℝ"),
    (r"\\mathcal\{N\}", "𝒩"),
    (r"\\mathcal\{L\}", "ℒ"),
    (r"\\mathcal\{F\}", "ℱ"),
    (r"\\mathcal\{T\}", "𝒯"),
    (r"\\mathrm\{Var\}", "Var"),
    (r"\\mathrm\{Cov\}", "Cov"),
    (r"\\mathrm\{Exp\}", "Exp"),
    (r"\\mathrm\{Gamma\}", "Gamma"),
    (r"\\mathrm\{Bernoulli\}", "Bernoulli"),
    (r"\\mathrm\{Unif\}", "Unif"),
    (r"\\mathrm\{M\}", "M"),
    (r"\\text\{([^}]*)\}", r"\1"),
    (r"\\operatorname\{([^}]*)\}", r"\1"),
    (r"\\boldsymbol\{\\sigma\}", "<b>σ</b>"),
    (r"\\boldsymbol\{\\mu\}", "<b>μ</b>"),
    (r"\\boldsymbol\{\\eta\}", "<b>η</b>"),
    (r"\\boldsymbol\{\\Delta\}", "<b>Δ</b>"),
    (r"\\mathbf\{S\}", "<b>S</b>"),
    (r"\\mathbf\{s\}", "<b>s</b>"),
    (r"\\mathbf\{w\}", "<b>w</b>"),
    (r"\\mathbf\{Y\}", "<b>Y</b>"),
    (r"\\mathbf\{X\}", "<b>X</b>"),
    (r"\\mathbf\{Z\}", "<b>Z</b>"),
    (r"\\mathbf\{1\}", "<b>1</b>"),
    (r"\\mathbf\{0\}", "<b>0</b>"),
    (r"\\bar\{\\Phi\}", "Φ̄"),
    (r"\\bar\{F\}", "F̄"),
    (r"\\bar\{r\}", "r̄"),
    (r"\\bar\{s\}", "s̄"),
    (r"\\bar\{\\varepsilon\}", "ε̄"),
    (r"\\bar\{\\eta\}", "η̄"),
    (r"\\bar\{\\sigma\}", "σ̄"),
    (r"\\bar\{g\}", "ḡ"),
    (r"\\tilde\{p\}", "p̃"),
    (r"\\hat\{\\sigma\}", "σ̂"),
    (r"\\hat\{\\theta\}", "θ̂"),
    (r"\\hat\{D\}", "D̂"),
    (r"\\sigma", "σ"),
    (r"\\theta", "θ"),
    (r"\\mu", "μ"),
    (r"\\lambda", "λ"),
    (r"\\kappa", "κ"),
    (r"\\gamma", "γ"),
    (r"\\alpha", "α"),
    (r"\\beta", "β"),
    (r"\\delta", "δ"),
    (r"\\Delta", "Δ"),
    (r"\\epsilon", "ε"),
    (r"\\varepsilon", "ε"),
    (r"\\eta", "η"),
    (r"\\psi", "ψ"),
    (r"\\Psi", "Ψ"),
    (r"\\phi", "φ"),
    (r"\\Phi", "Φ"),
    (r"\\Gamma", "Γ"),
    (r"\\tau", "τ"),
    (r"\\infty", "∞"),
    (r"\\sum", "∑"),
    (r"\\prod", "∏"),
    (r"\\int", "∫"),
    (r"\\partial", "∂"),
    (r"\\nabla", "∇"),
    (r"\\cdot", "·"),
    (r"\\times", "×"),
    (r"\\pm", "±"),
    (r"\\le", "≤"),
    (r"\\ge", "≥"),
    (r"\\neq", "≠"),
    (r"\\equiv", "≡"),
    (r"\\approx", "≈"),
    (r"\\sim", "∼"),
    (r"\\propto", "∝"),
    (r"\\top\b", "⊤"),
    (r"\\to\b", "→"),
    (r"\\rightarrow\b", "→"),
    (r"\\Longrightarrow\b", "⇒"),
    (r"\\Longleftrightarrow\b", "⇔"),
    (r"\\in\b", "∈"),
    (r"\\notin\b", "∉"),
    (r"\\subset\b", "⊂"),
    (r"\\forall\b", "∀"),
    (r"\\exists\b", "∃"),
    (r"\\perp\\!\\!\\!\\perp", "⊥"),
    (r"\\ln\b", "ln"),
    (r"\\log\b", "log"),
    (r"\\exp\b", "exp"),
    (r"\\max\b", "max"),
    (r"\\min\b", "min"),
    (r"\\sup\b", "sup"),
    (r"\\lim\b", "lim"),
    (r"\\lfloor", "⌊"),
    (r"\\rfloor", "⌋"),
    (r"\\mid\b", " | "),
    (r"\\%", "%"),
    (r"\\,", " "),
    (r"\\;", " "),
    (r"\\!", ""),
    (r"\\quad\b", "&emsp;"),
    (r"\\qquad\b", "&emsp;&emsp;"),
    (r"\\left", ""),
    (r"\\right", ""),
    (r"\\bigl", ""),
    (r"\\bigr", ""),
    (r"\\Bigl", ""),
    (r"\\Bigr", ""),
    (r"\\blacksquare", "■"),
    (r"\\dots", "…"),
    (r"\\cdots", "⋯"),
]


def _extract_braced(s: str, start: int) -> tuple[str, int]:
    """Extract balanced {...} content starting at s[start] == '{'."""
    depth = 0
    for i in range(start, len(s)):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[start + 1:i], i + 1
    return s[start + 1:], len(s)


def _replace_cmd1(s: str, cmd: str, fn) -> str:
    token = "\\" + cmd + "{"
    while token in s:
        idx = s.index(token)
        arg, end = _extract_braced(s, idx + len(cmd) + 1)
        s = s[:idx] + fn(arg) + s[end:]
    return s


def _replace_cmd2(s: str, cmd: str, fn) -> str:
    token = "\\" + cmd + "{"
    while token in s:
        idx = s.index(token)
        a1, p1 = _extract_braced(s, idx + len(cmd) + 1)
        if p1 < len(s) and s[p1] == "{":
            a2, p2 = _extract_braced(s, p1)
            s = s[:idx] + fn(a1, a2) + s[p2:]
        else:
            break
    return s


def _tex_to_html_math(expr: str) -> str:
    s = expr.strip()
    # Preserve literal escaped braces \{ \} via private-use placeholders
    s = s.replace(r"\{", "\uE001").replace(r"\}", "\uE002")
    s = s.replace(r"\%", "%")
    # Handle structured commands with balanced brace extraction (handles nested braces cleanly!)
    s = _replace_cmd2(s, "stackrel", lambda top, base: f"{base}<sup>({top})</sup>")
    s = _replace_cmd1(s, "xrightarrow", lambda top: f"→<sup>{top}</sup>")
    s = _replace_cmd2(s, "binom", lambda n, k: f"C({n},{k})")
    s = _replace_cmd1(s, "text", lambda t: t)
    s = _replace_cmd1(s, "operatorname", lambda t: t)
    s = _replace_cmd1(s, "mathbf", lambda t: f"<b>{t}</b>")
    s = _replace_cmd1(s, "overline", lambda t: f'<span style="text-decoration:overline">{t}</span>')
    # Handle \underbrace{A}_{B}
    while r"\underbrace{" in s:
        idx = s.index(r"\underbrace{")
        a1, p1 = _extract_braced(s, idx + len(r"\underbrace"))
        label = ""
        if p1 + 1 < len(s) and s[p1:p1 + 2] == "_{":
            a2, p1 = _extract_braced(s, p1 + 1)
            label = f"<sub>[{a2}]</sub>"
        s = s[:idx] + f"[{a1}]{label}" + s[p1:]
    # Balanced nested \frac and \sqrt
    for _ in range(4):
        s = _replace_cmd2(s, "frac", lambda a, b: f"({a})/({b})")
        s = _replace_cmd1(s, "sqrt", lambda a: f"√({a})")
    # Symbol substitutions
    for pat, rep in LATEX_SYMBOLS:
        s = re.sub(pat, rep, s)
    # Handle double-bar \bar{\bar{r}} cleanly
    s = _replace_cmd1(s, "bar", lambda t: f"{t}̄")
    # Subscripts & superscripts with balanced braces first
    while "_{" in s:
        idx = s.index("_{")
        arg, end = _extract_braced(s, idx + 1)
        s = s[:idx] + f"<sub>{arg}</sub>" + s[end:]
    while "^{" in s:
        idx = s.index("^{")
        arg, end = _extract_braced(s, idx + 1)
        s = s[:idx] + f"<sup>{arg}</sup>" + s[end:]
    s = re.sub(r"_([A-Za-z0-9\*λμσ]+)", r"<sub>\1</sub>", s)
    s = re.sub(r"\^([A-Za-z0-9\*\-\+⊤]+)", r"<sup>\1</sup>", s)
    s = s.replace("{", "").replace("}", "")
    s = s.replace("\uE001", "{").replace("\uE002", "}")
    return s


def convert_markdown_math(md_text: str) -> str:
    # Display math $$...$$
    def _disp(m: re.Match) -> str:
        inner = _tex_to_html_math(m.group(1))
        return f'\n<div class="eq-block">{inner}</div>\n'

    text = re.sub(r"\$\$(.+?)\$\$", _disp, md_text, flags=re.DOTALL)

    # Inline math $...$ (avoid matching escaped \$ or currency)
    def _inl(m: re.Match) -> str:
        inner = _tex_to_html_math(m.group(1))
        return f'<span class="math-inline">{inner}</span>'

    text = re.sub(r"(?<!\\)\$([^$\n]+?)(?<!\\)\$", _inl, text)
    return text


CSS = """
@page {
  size: A4;
  margin: 22mm 20mm 22mm 20mm;
  @top-center {
    content: "事后选池对动态量化策略的有限样本交互偏差：双穿零消失律、多头迁移与行业实证审计";
    font-family: "Noto Sans CJK SC", sans-serif;
    font-size: 8pt;
    color: #555555;
    border-bottom: 0.4pt solid #cccccc;
    padding-bottom: 4pt;
    margin-bottom: 8pt;
  }
  @bottom-center {
    content: "— " counter(page) " —";
    font-family: "Noto Serif CJK SC", serif;
    font-size: 8.5pt;
    color: #444444;
  }
}
@page :first {
  @top-center { content: none; }
}
body {
  font-family: "Noto Serif CJK SC", "DejaVu Serif", serif;
  font-size: 10pt;
  line-height: 1.62;
  color: #1a1a1a;
  text-align: justify;
}
h1 {
  font-family: "Noto Sans CJK SC", sans-serif;
  font-size: 16.5pt;
  font-weight: 700;
  text-align: center;
  line-height: 1.35;
  margin-top: 0;
  margin-bottom: 10pt;
  color: #111111;
}
h2 {
  font-family: "Noto Sans CJK SC", sans-serif;
  font-size: 12pt;
  font-weight: 700;
  margin-top: 16pt;
  margin-bottom: 6pt;
  padding-bottom: 2.5pt;
  border-bottom: 1pt solid #2c3e50;
  color: #1c2833;
  page-break-after: avoid;
}
h3 {
  font-family: "Noto Sans CJK SC", sans-serif;
  font-size: 10.5pt;
  font-weight: 700;
  margin-top: 11pt;
  margin-bottom: 4pt;
  color: #2c3e50;
  page-break-after: avoid;
}
p {
  margin-top: 0;
  margin-bottom: 7pt;
}
blockquote {
  margin: 8pt 0 10pt 0;
  padding: 7pt 11pt;
  background-color: #f6f8fa;
  border-left: 3pt solid #2c3e50;
  font-size: 9.3pt;
  line-height: 1.55;
}
.eq-block {
  font-family: "Noto Serif CJK SC", "DejaVu Serif", serif;
  font-size: 9.8pt;
  text-align: center;
  margin: 8pt 0;
  padding: 5pt 8pt;
  background-color: #fafbfc;
  border-radius: 3pt;
  page-break-inside: avoid;
}
.math-inline {
  font-family: "Noto Serif CJK SC", "DejaVu Serif", serif;
}
code {
  font-family: "Noto Sans Mono CJK SC", "DejaVu Sans Mono", monospace;
  font-size: 8.6pt;
  background-color: #f1f3f5;
  padding: 0.5pt 3pt;
  border-radius: 2pt;
}
table {
  width: 100%;
  border-collapse: collapse;
  margin: 9pt 0 12pt 0;
  font-size: 8.4pt;
  line-height: 1.4;
  page-break-inside: avoid;
}
thead th {
  font-family: "Noto Sans CJK SC", sans-serif;
  font-weight: 700;
  background-color: #eef2f6;
  border-top: 1.4pt solid #1a1a1a;
  border-bottom: 0.9pt solid #1a1a1a;
  padding: 4.5pt 5pt;
  text-align: left;
}
tbody td {
  border-bottom: 0.4pt solid #d0d7de;
  padding: 3.8pt 5pt;
  vertical-align: top;
}
tbody tr:last-child td {
  border-bottom: 1.2pt solid #1a1a1a;
}
img {
  display: block;
  max-width: 98%;
  margin: 8pt auto 4pt auto;
  border: 0.4pt solid #e0e4e8;
}
.fig-caption {
  font-family: "Noto Sans CJK SC", sans-serif;
  font-size: 8.6pt;
  color: #444444;
  text-align: center;
  margin-bottom: 10pt;
}
hr {
  border: none;
  border-top: 0.7pt solid #cccccc;
  margin: 12pt 0;
}
ul, ol {
  margin-top: 3pt;
  margin-bottom: 7pt;
  padding-left: 18pt;
}
li {
  margin-bottom: 3pt;
}
"""


def build_pdf(md_path: Path = Path("paper/manuscript.md"), pdf_path: Path = Path("paper/manuscript.pdf")) -> None:
    raw = md_path.read_text(encoding="utf-8")
    processed = convert_markdown_math(raw)
    body_html = markdown.markdown(processed, extensions=["tables", "fenced_code"])
    full_html = f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8"/>
<style>{CSS}</style>
</head>
<body>
{body_html}
</body>
</html>
"""
    html_out = pdf_path.with_suffix(".html")
    html_out.write_text(full_html, encoding="utf-8")
    weasyprint.HTML(string=full_html, base_url=str(md_path.parent.resolve())).write_pdf(str(pdf_path))
    print(f"[PAPER-PDF] Built {pdf_path} ({pdf_path.stat().st_size:,} bytes) from {md_path}")


if __name__ == "__main__":
    build_pdf()
