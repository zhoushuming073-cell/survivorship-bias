"""Print the V6 manuscript and proofs. Requires Pandoc and a working XeLaTeX."""
from pathlib import Path
import posixpath
import re
import subprocess
import sys

SRC=Path(__file__).resolve().parent
OUT=Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True,exist_ok=True)
REF='https://github.com/zhoushuming073-cell/survivorship-bias/blob/research/v6-information-boundary-audit/'
HEADER=r"""
\usepackage{fancyhdr}
\setlength{\headheight}{15pt}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\textsf{NESTED GAUSSIAN RANKINGS \quad / \quad V6}}
\fancyhead[R]{\footnotesize\textsf{WORKING PAPER}}
\fancyfoot[C]{\thepage}
\setlength{\emergencystretch}{3em}
\setlength{\tabcolsep}{3pt}
\setlength{\parskip}{5pt}
\widowpenalty=8000
\clubpenalty=8000
\let\oldmathdisplay\[
\let\endoldmathdisplay\]
\renewcommand{\[}{\begingroup\small\oldmathdisplay}
\renewcommand{\]}{\endoldmathdisplay\endgroup}
"""
def acquire(name):
    def repl(m):
        target=m.group(1)
        return m.group() if target.startswith('http') else ']('+REF+posixpath.normpath('v6/'+str(Path(name).parent)+'/'+target)+')'
    text=re.sub(r'\]\(([^)]+)\)',repl,(SRC/name).read_text())
    return text
(OUT/'header.tex').write_text(HEADER)
(OUT/'V6.md').write_text(
    acquire('PAPER.md')+'\n\n\\clearpage\n\n'+acquire('theory/FRONTIER.md'))
subprocess.run(['pandoc','V6.md','-f','markdown+tex_math_dollars+raw_tex',
    '-s','-t','latex','-H','header.tex','-V','geometry:margin=0.92in','-V','papersize:a4',
    '-V','fontsize:11pt','-V','colorlinks:true','-V','urlcolor:teal','-o','V6.tex'],cwd=OUT,check=True)
for _ in range(2):
    subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','V6.tex'],cwd=OUT,check=True)
