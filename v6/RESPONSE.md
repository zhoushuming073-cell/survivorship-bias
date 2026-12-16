# Internal review: claim-by-claim disposition

V5 base c999667b138f5baffc16268a4d4113592751e0e7. Only v6/ is added; V5 is not replaced. No journal submission or external reviewer.

| Finding | Disposition | Evidence |
|---|---|---|
| Direct overlap of V5 scalar kernel, Gaussian analytic obstruction and single-stage depth result | Withdraw any generic or scalar priority claim. Shah and Li are cited by proposition and equation; Chen et al. and other origins retained. | PAPER §4, independent REFEREE |
| Rank facets and Gaussian orthogonal decomposition are known | Treat as tools, not results. Credit Mikkelsen–Hansen, Tibshirani and Dharamshi et al. | PAPER §4; proof §§2–3 |
| V5 two-asset equality and unknown diagonal variances | Rechecked, not retracted. General proof ties the special case to independent relative payoffs and a genuine conditional-density correction. | Proof §§3,5 |
| General K required a non-cancellation argument and exactly which covariance can be unknown | Prove for all fixed positive definite cross-sectional covariances. Retain T≥3 for unknown covariance. Same sign for all leading terms; missing assets and the control cannot cancel. | Proof §§3–4 |
| Singular or degenerate rankings contradict blanket extrapolation | Explicit counterexamples for rank-one common noise, K=N, r=K; a different one-stage linear-payoff problem requires a strict boundary. | PAPER §6, proof §5 |
| Negative simulations and same-target comparisons should be visible | Preserve all four sign-sensitive omission controls and separate actual changed targets. Do not claim the unbiased estimator has smallest risk against biased alternatives. | Table 1, endpoint CSV |
| More market backtests cannot establish the boundary | Do not rerun them. V5 historical evidence and limitations stand. Add only correlated endpoint diagnostics, two independent references, and invariance tests. | Pre-outcome protocol, both code paths |
| Peer/priority status | Internal technical pass; human specialist replication and broader search before submission. No general portfolio return inference, no first-to-prove declaration. | REFEREE final disposition |

The protocol originally describes the fresh reference informally as a split Gaussian mean plus payoff integration. The implementation integrates the known fresh payoff conditional on ranks instead of simulating it, and uses two independent scrambled Sobol streams for the two rank distributions. This makes the same estimand easier to check. The referee uses deterministic integration as a second path. Neither error diagnostic is a rigorous error enclosure. No scene, optimizer or seed was changed in response to any outcome.
