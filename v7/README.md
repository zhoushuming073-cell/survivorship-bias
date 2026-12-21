# V7 | The price of unbiased evaluation in nested Gaussian rankings

[English working paper](paper/main.pdf) · [中文研究结论](REPORT_ZH.md) · [Internal review](round3/verdict.md) · [Failure log](FAILURES.md)

The parent is [V6 revision 9d3c255](https://github.com/zhoushuming073-cell/survivorship-bias/tree/9d3c255db87409cfcbf0648d482223350c2f98a3/v6-revision). The [original V7 snapshot](https://github.com/zhoushuming073-cell/survivorship-bias/tree/5c8344bb8941e9075d07695138eb4f59706569f4/v7) adds only `v7/`. No upstream release or external referee endorsement is implied. This AI-assisted draft needs author verification. The linked repository in the bibliography should be anonymized according to the eventual journal's rules.

[Project overview](../README.md) · [V6 revised manuscript](../v6-revision/manuscript/main.pdf) · [Version history](../docs/RESEARCH-MAP.md)

## What to read

1. Theorems 1 and 2 give fixed-dimensional minimax rates and a sharp special case. Section 2 includes a standard implicit unrestricted characterization. The explicit plug-in achieves the rate. Section 3 separates the known UMVU, the simultaneous full-covariance UMVU and an implementable rate-attaining procedure. Section 4 proves the constant. Proposition 1 concerns only a particular control.
2. [First round](round1/) includes independent proofs, alternate routes, failed directions, reference checks and unedited scratch derivations. The initial sharp note explicitly corrects its own prefactor. The manuscript takes precedence.
3. [Cross-examination](round2/) covers counterarguments, numerical anomalies and overlap. See [prior comparisons](round2/prior.md) and [the rotation argument](round2/alternative.md). Higher-order claims in attack.md remain outside the accepted results.
4. [Fresh review](round3/independent.md), [final decisions](round3/verdict.md) and [additional checks](round3/addendum.md) distinguish the raw assessment from the review after reading round two. The review is internal to this AI-assisted investigation.

## Reproduce

From this directory, use Python 3.12.16 with the pinned numerical packages. The scripts require no network, data files or proprietary software. Install packages only if missing. A TeX installation with latexmk, pdfLaTeX and the listed packages in paper/main.tex is needed for rebuilding the paper. The compiled paper and figure are included. Run in a clean working copy since results are regenerated.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
bash reproduce.sh --numeric-only
sha256sum --check NUMERICS.sha256
bash reproduce.sh
```

The last command repeats the numerical run and rebuilds the PDF. The script pins BLAS threads and uses up to three processes. Hashes cover the original numerical files and generated figure. Byte matching can depend on BLAS, fonts and platform. For other environments compare floating-point entries with tolerances. PDF typesetting metadata is excluded from this check except for the timestamp-free risk figure.

| Source | Output and use |
|---|---|
| src/optimal.py, src/test_optimal.py | Rate-optimal disjoint-pair procedure, randomized integrals, plug-in, invariance and dense integration checks |
| src/edge.py | edge.csv and witness.csv, direct comparison and simple two-point test |
| src/haar.py, src/haar_check.py, src/haar_reference.py | Conditional frame estimates, enumerated numerical check, scrambled Sobol check |
| src/sharp.py | Three mean patterns at two q values, five sample sizes and two auxiliary draws per panel |
| src/checksharp.py, src/checksharp_repeat.py | Infinite-separation identity, flat plug-in quadrature and targeted follow-ups |
| src/figures.py | paper/risk.pdf from stored tables |

## Archive interface

The array has T rows and N columns. Output is in the same units as the input. The Haar audit uses a separate evaluator in basis points. The following example can run from v7/ with PYTHONPATH=src.

```python
import numpy as np
from optimal import unbiased, known, plugin
archive = np.random.default_rng(5).normal(size=(12, 4))
x = unbiased(archive, q=7, L=5, k=3, r=1)
y = unbiased(archive, q=7, L=5, k=3, r=1, frames=32)
z = known(archive.mean(0), np.eye(4), 12, q=7, L=5, k=3, r=1)
p = plugin(archive, q=7, L=5, k=3, r=1, band=(0.5, 2.0))
```

The first call averages disjoint full-circle statistics. The second approximates the unknown full-cone UMVU. The third approximates the known-covariance UMVU. The last allows bias. The optional seed argument replays auxiliary draws. Exact integral statements differ from finite randomized approximations. Avoid fixing numerical quadrature randomness across repeated experiments when interpreting unbiasedness. At tiny positive slack the floating point calculation may lose precision. Exactly zero slack takes a separate formula. The formulas assume continuous Gaussian data. Discretization, repeated archive columns and arbitrary deterministic ties can require additional handling.

## Records

The original repository remains intact. For an audit use `git log --oneline 5c8344b -- v7` and `git diff --stat 9d3c255 5c8344b -- v7`. All scripts needed to reproduce the V7 tables are under src. V6 derived scalar quadratures are embedded with source attribution. The archive stores design parameters, seeds, counts, estimates and aggregate uncertainties. The millions of simulated temporary draws are regenerated from seeds. See [PROTOCOL.md](PROTOCOL.md) for scope.
