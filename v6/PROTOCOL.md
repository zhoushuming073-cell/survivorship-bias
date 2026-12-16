# V6 audit and targeted endpoint check

Baseline research/v5-post-selection-inference at c999667b138f5baffc16268a4d4113592751e0e7. V5 outcomes, hypotheses, and the candidate V6 generalization were known. This is a prospective computational freeze and internal audit, not preregistration with a journal or search registry.

1. Recheck V5 necessity incl. summing competing pairs, realization of the equality endpoint, and integration without known Gaussian variance. Separate literal mathematical correctness, empirical relevance, and priority. Targeted primary-literature search audits results and proof methods, not only titles. When a formulation is already known, attribute or withdraw it. No blind external referee or submission.
2. Extend only if a proof survives independent technical review. Candidate: known or unknown positive-definite contemporaneous covariance, arbitrary N >= 3, 2 <= K < N, inner top r < K, independent dates with Gaussian returns, full mean vector unrestricted. Candidate boundary outer information T/(1+lambda) plus lag information L <= T. Explicitly check K=N and r=K degeneracies and robustness to singularity. Do not assert a market fact. Report uncertainty rather than filling gaps with more simulation.
3. New numerical work: randomized outer screen and independent fresh payoff reference (split Gaussian means and payoff integration), versus angular estimator at the exact boundary and residual-contrast split in the interior. Report the changed target at each lambda, point error, MCSE, variance and omission-of-correction control. Keep all outcomes. Same historical market data are not rerun: they do not identify this exact boundary.
4. Numerical cases below. Returns decimal, lag payoff is long-only average of highest r lag scores minus within-subset equal weight. Sigma = diag(sigma) R diag(sigma), R_ij=rho^|i-j|. End = lambda=L/(T-L), interior=lambda=2*L/(T-L). Simulate using independent draw roles and PCG64 seed [20261217, cell zero-based, role] or equivalent logged change. 240,000 outer estimator replications per cell and per setting. Ground truth integrate rankings and use independent deterministic/QMC cross-check, or independent split-factor QMC with 12 draws of 2^16 points and reported between-scramble SE. Log any deviations and don't retune cells to pass tests.

| idx | N,K,r,T,L | mu | sigma | rho |
|:--:|:--|:--|:--|--:|
| 0 | 3,2,1,120,1 | .04, 0, 0 | .03, .015, .09 | 0 |
| 1 | 4,3,1,7,2 | .04, .012, .008, -.005 | .025, .055, .032, .080 | .35 |
| 2 | 4,3,2,7,2 | .04, .012, .008, -.005 | .025, .055, .032, .080 | .35 |
| 3 | 5,4,2,8,3 | .045, .02, .008, .007, -.02 | .03, .047, .028, .075, .038 | .65 |

5. Key identity tests: endpoint matches independent reference within uncertainty (flag discrepancies, no outcome stopping); interior estimator does too; scene 0 endpoint truth matches archived V5; implementation invariant to common shifts and appropriate relabeling, parity of top-1 and bottom-1 when complementary. Any hidden or changed target is a failure. This simulation cannot validate tail-growth necessity, which must be proved.
