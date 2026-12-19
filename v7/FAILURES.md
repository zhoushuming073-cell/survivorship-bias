# Failure, scope and challenge log

These are retained research outcomes. The R1 and R2 records and Git history preserve the earlier arguments and implementations.

| Attempt | Evidence and decision |
|---|---|
| Infer a universal penalty from raw corrected vs omitted RMSE | Invalid. A single-frame estimator is generally inefficient. Infinite-frame risks are estimated using independent conditional products. Omission is only one biased comparator. |
| A risk pole in the leftover T−q−L | False as a general lower bound. The raw independent payoff explodes. Sign-paired circle integration controls it. See results/edge.csv. |
| Universal 1/T unrestricted rate | Fails at heterogeneous outer swaps. Known heterogeneity and unknown-scale terms are separate. Taking an unrestricted covariance supremum without normalization makes the risk infinite. |
| All means tied or a single exposed pair always gives the worst constant | A second, lower, tied group contributes through the control for K=2 and N≥4. The sharp upper proof explicitly permits several overlapping ties. |
| Incorrect diagonal factor in round1/sharp.md | The scratch display drops a square root. Its immediate correction and subsequent independent checks give d(T/L)^(3/2). Only the corrected factor is used. |
| Three negative cross-product estimates | Flat configuration, UMVU at T=256 and 4096 with q=1, plug-in at T=16384 with q=4. Signed risk estimates are retained in sharp.csv. Targeted fresh simulations or plug-in quadrature in checksharp*.csv are positive. No clipping. |
| 3.76 standard-error excursion | Two groups at T=256, q=4. Reproduced with seed 74533. Frozen-selection paired residual is 1.20 standard errors. Fresh 1.2 million-panel result is 1.17. Follow-ups selected after inspection. |
| Auxiliary randomness | R3 identified fixed default seeds in the first implementation. Defaults now draw fresh randomness. Stress tests request explicit seeds. The earlier implementation is retained in commit 2cb8eca. |
| Literature priority | Scalar spikes, weak-limit reductions, conditioning and variance contraction have precedents. No priority certificate. Search terms, retrieval gaps and direct links are in round1/prior.md and round2/prior.md. |
| Higher-order sign changes | The Pell-sequence calculation and higher-order residual expansion are archived research leads. R3 recommends separate review. They are not claims of this paper. |
| V6 numerical discrepancy | The old section 6.2 statement below 0.1 square bp fails in Cell 3. The archived changes are about 0.169 square bp. V6 files remain unchanged. |
| Execution | Initial repository access encountered a certificate-chain error. The public clone's pinned parent was checked against the known full ID. The environment restarted after R2. The first R3 launch left no verdict, so a fresh reviewer completed both passes. The local TeX installation lacked a prebuilt format. A private TeX format generated from the installed distribution compiled the paper. No upstream push was made. |

Theorems in the paper assume fixed rank dimensions, independent Gaussian rows and bounded spectral scales for uniform constants. Unknown covariance T=2 remains outside scope. No global sharp constant for all ranks, no closed-form unrestricted minimax procedure and no high-dimensional, non-Gaussian or empirical-market claims are made.
