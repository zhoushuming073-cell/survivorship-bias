# Round 1. Risk after averaging over residual rotations

This exploratory simulation used 50,000 independent Gaussian archives per design and 16 independent Haar pairs per archive. It addresses two questions. How much of the angular estimator's risk can be removed by averaging? Does the same-target comparison with the omitted-facet control persist after all directional noise disappears? All comparisons use the same archive, target and directions for both procedures. No new signal or payoff observations enter the estimates.

## Construction and interpretation

Write the archive in orthogonal coordinates as the sample mean S and a residual matrix R with T−1 rows. Conditional on the archive, use Gram–Schmidt on two independent Gaussian vectors in dimension T−1 to generate one uniform orthonormal frame (a,b). Evaluate the manuscript's two-root estimator on (S,aᵀR,bᵀR), and its control on the same inputs with the whole facet correction omitted.

Each frame has the same unconditional estimator law as a fixed pair of residual contrasts. Averaging over frames gives a function of S and RᵀR since matrices with the same Gram matrix are related by a left orthogonal transformation, including when rank deficient. Conditional on S and RᵀR, the residual distribution is invariant to that transformation. The frame average therefore equals the conditional expectation of the fixed-pair estimator given the complete sufficient statistic. For the corrected estimator this identifies the UMVU estimator under unrestricted unknown covariance. The conditioned control retains its own expectation, which can differ from the target. This argument uses the theoretical sufficiency and completeness results. Numerical agreement cannot prove them.

For either procedure, let Z_j be the value from frame j, m its conditional mean given the archive, and v its conditional variance. At target θ, the risk from averaging d fresh frames is

    R_d = E[(m−θ)²] + E[v]/d.

The infinite-frame risk R_∞ is estimated by averaging the following contributions over independent archives, with H = 16, e_j = Z_j − θ, and s² the within-archive sample variance with denominator H−1.

    U = [(Σ e_j)² − Σ e_j²] / [H(H−1)] = (mean(Z)−θ)² − s²/H.

Conditional independence gives E[U | archive] = (m−θ)². U can be negative on individual archives. We do not truncate it. U+s²/d estimates R_d and s² estimates the full reduction R_1−R_∞. In particular d=1 uses the average of all 16 individual squared errors and d=16 uses the observed squared error of their mean. The d=4 entry is also obtained from this identity. This does not yield the exact conditional estimator on any one archive.

For the corrected-minus-control MSE gap, form the difference of contributions within each archive and divide its across-archive sample SD by √50,000 for its paired MCSE. RMSE is the square root of estimated MSE and its MCSE uses the delta method, with the paired difference evaluated after scaling each loss by 1/(2 RMSE). RMSE itself can have small finite-simulation bias. The estimated single-archive SD is the square root of the across-archive variance of the H-average plus mean(s²)(1/d−1/H). Every row uses the H-average to estimate the common mean and its MCSE. This explains identical means across d. These MCSEs condition on the reference value.

## Numerical results

RMSEs are in bp. The last column gives the corrected-minus-omitted MSE gap at infinity with its paired MCSE in parentheses, both in bp². All numbers come from results/haar.csv. It also contains means, biases, single-archive SDs, MCSEs, separate MSEs, and uncertainty in the finite-to-infinite MSE reduction.

| Design | Target | Corrected 1 | Corrected 16 | Corrected ∞ | Omit 1 | Omit 16 | Omit ∞ | Gap ∞ (MCSE) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C0 | 36.4557 | 179.04 | 81.24 | 70.03 | 207.20 | 113.77 | 104.62 | -6040.7 (97.0) |
| C1 | 26.7962 | 177.07 | 121.91 | 117.32 | 123.41 | 77.17 | 73.05 | 8426.5 (77.9) |
| C2 | 6.5361 | 109.61 | 74.92 | 72.02 | 77.62 | 48.73 | 46.17 | 3054.8 (28.8) |
| C3 | -26.8227 | 67.12 | 50.78 | 49.50 | 46.43 | 30.87 | 29.54 | 1577.6 (11.2) |
| S1 | -20.5214 | 88.88 | 64.53 | 62.57 | 58.52 | 33.89 | 31.58 | 2918.6 (20.8) |
| S2 | -14.7562 | 120.44 | 88.99 | 86.49 | 72.83 | 42.04 | 39.13 | 5948.6 (38.1) |
| Equal | 0.0000 | 69.89 | 44.87 | 42.68 | 39.65 | 20.87 | 18.97 | 1462.3 (11.0) |
| SmallT | 0.0000 | 104.78 | 98.24 | 97.79 | 48.76 | 32.41 | 31.02 | 8601.3 (61.8) |
| Near | 0.0163 | 45.79 | 20.94 | 18.11 | 34.39 | 11.94 | 8.56 | 254.9 (2.3) |
| Example | -19.6251 | 49.13 | 28.60 | 26.68 | 43.05 | 19.74 | 17.09 | 419.6 (4.1) |

C0 through C3 and S1 through S2 retain the six manuscript designs. Equal uses S1 with all means zero. SmallT uses Equal with T=3, L=2. Near and Example use N=3, K=2, r=1, T=120, L=20 and Σ=0.05²I. Their means are (0.001,0,−0.0005) and (0.014,0.011,0). The source lists all inputs. In every case q=T−L.

Only C0 among the six earlier designs favors correction in the one-frame comparison, and the same pattern holds at infinity. C0 loses 27,151 (MCSE 78) bp² from its corrected MSE by conditioning. That reduction is about 85% of one-frame risk. C3 loses 2,055 (6) bp², about 46%. The remaining corrected RMSE exceeds the absolute target in all ten cases. Even when the target is exactly zero, conditioning leaves sampling variation. At T=3 every frame spans the same plane, so the two-root correction is fixed across frames within an archive. Both methods consequently lose the same amount of risk and their MSE gap is constant in d. Comparisons here do not establish a uniform risk ranking. The control is generally biased and is not a hard-screen backtest. The projected corrected risk pertains only to the unknown-covariance unbiased class.

## Verification and provenance

The six original references are the archived order-144 quadratures from v6-revision/reproduction/out/original_4cells_paired_risk.csv and supplementary_n5k3_paired_risk.csv at commit 9d3c255db87409cfcbf0648d482223350c2f98a3. These high-dimensional quadratures were not recomputed in this experiment. The two equal-mean targets vanish identically. For independent three-candidate designs we condition on the excluded score and integrate the product of the two inclusion probabilities against its Gaussian density. The inner payoff uses the exact pair formula. This also reproduces C0 to 1e−10 bp.

A fresh reference check used 24 independent scrambled Sobol replicates, each with independent outer and inner streams of 65,536 points each. Within each stream, full ranking frequencies determine pool probabilities or mean payoffs via exhaustive lookup. We combine the two empirical vectors for each replicate and use the between-replicate sample SD divided by √24. This implementation uses neither endpoint statistic. In results/haar_reference.csv the largest absolute shift from the reference is 0.01347 bp. Every nonzero discrepancy is within 1.43 replicate-based MCSEs. Replacing the reference with these estimates changes any paired MSE gap by less than 0.59 bp², by the identity −2(change in target)(mean corrected − mean omitted). This is a sensitivity check, not a certified quadrature error bound. The optional check_bp column of results/haar.csv refers separately to the archived QMC checks on C1–S2 and direct integration for C0.

An independent trigonometric implementation enumerated all pools on 200 draws per design. The largest discrepancy from algebraic roots and rank counts was below 5×10⁻¹³ bp. Every covariance passed the eigenvalue check. All corrected sample means were within 1.82 simulation MCSEs of their respective references. No design, negative contribution or failed run was discarded. All reported checks passed. The exercise is exploratory and uses fixed small dimensions. Neither sign patterns nor numerical precision claims extrapolate beyond these designs.

## Reproduction

Run from the v7 directory with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The main run uses PCG64 seed [7227021, zero-based design index], batches of 500 and three worker processes. The independent reference seeds use [7227022, index, scramble, stage]. The direct check seed is 542377. The algebraic evaluator and frame generation adapt the supplied bias_v6_rotation.py. The main program's SHA-256 recorded before execution was e13b539c8f62afb7da878df56b208433aec70c4db6824895444acb6615d9a8f2.

```sh
OPENBLAS_NUM_THREADS=1 python src/haar.py
OPENBLAS_NUM_THREADS=1 python -B src/haar_check.py > results/haar_check.txt
OPENBLAS_NUM_THREADS=1 python -B src/haar_reference.py > results/haar_reference.csv
```
