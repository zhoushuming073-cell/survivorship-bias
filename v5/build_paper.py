"""Optional printable draft, including proofs. Requires pandoc, XeLaTeX and Matplotlib."""
import argparse
import os
from pathlib import Path
import posixpath
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
URL='https://github.com/zhoushuming073-cell/survivorship-bias/blob/research/v5-post-selection-inference/'
cli = argparse.ArgumentParser()
cli.add_argument('folder',type=Path)
args = cli.parse_args()
dest = args.folder.resolve()
dest.mkdir(parents=True,exist_ok=True)
os.environ.setdefault('MPLCONFIGDIR',str(dest/'mpl'))
subprocess.run([sys.executable,str(ROOT/'figure.py'),str(dest)],check=True)
parts=[]
for fn in ['PAPER.md','theory/RESULTS.md','theory/UNKNOWN_VARIANCE.md']:
    text=(ROOT/fn).read_text()
    def link(m):
        target=m.group(1)
        if target.startswith('http'):
            return m.group()
        if target=='out/tie.svg':
            return '](tie.png)'
        return ']('+URL+posixpath.normpath('v5/'+str(Path(fn).parent)+'/'+target)+')'
    text=re.sub(r'\]\(([^)]+)\)',link,text)
    if fn!='PAPER.md':
        parts.append(r'\clearpage')
    text=text.replace('**Table 1.**',r'\par\noindent **Table 1.**')
    parts.append(text)
header=r"""
\usepackage{fancyhdr}
\setlength{\headheight}{15pt}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\textsf{EX-POST ASSET SELECTION \quad / \quad V5}}
\fancyhead[R]{\footnotesize\textsf{WORKING PAPER}}
\fancyfoot[C]{\thepage}
\setlength{\emergencystretch}{3em}
\setlength{\tabcolsep}{4pt}
\setlength{\parskip}{5pt}
\widowpenalty=8000
\clubpenalty=8000
\let\oldmathdisplay\[
\let\endoldmathdisplay\]
\renewcommand{\[}{\begingroup\small\oldmathdisplay}
\renewcommand{\]}{\endoldmathdisplay\endgroup}
"""
(dest/'header.tex').write_text(header)
(dest/'V5.md').write_text('\n\n'.join(parts))
subprocess.run(['pandoc','V5.md','-f','markdown+tex_math_dollars+raw_tex-implicit_figures',
    '-s','-t','latex','-H','header.tex','-V','geometry:margin=0.94in','-V','papersize:a4',
    '-V','fontsize:11pt','-V','colorlinks:true','-V','urlcolor:teal','-o','V5.tex'],cwd=dest,check=True)
for i in range(2):
    subprocess.run(['xelatex','-no-shell-escape','-interaction=nonstopmode','-halt-on-error','V5.tex'],
                   cwd=dest,check=True)
