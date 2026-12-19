# Independent checks of the sharp-risk experiment

## Exact check at infinite group separation

For N=4, K=2, r=1, Σ=I, consider sending the gap 12 to infinity in each of the two separated designs. The selected pair becomes 12 and every between-group spread has a fixed sign. This gives an exact limiting experiment at fixed T. It approximates the finite-gap simulations. For example, at gap 12, a union bound on an outer inversion in the two-block design is 4Φ(−12√(q/2)). That bound alone does not bound risk error.

Write k=√(m/L), X=√(T/2)(S_i−S_j) for a tied pair, F=Φ(X/k)−1/2. Integrating the half absolute inner spread and subtracting its facet term gives the centered tied-pair contribution

    h = √(2/T)[XF − φ(X/k)/k].

Its mean is zero by integration by parts. In the second moment E[X²F²]=E[F²]+2E[XFφ(X/k)]/k, cancelling the cross term. The two Gaussian variables X−kZ₁ and X−kZ₂, with independent standard normals X,Z₁,Z₂, have correlation L/T. The Gaussian orthant formula yields E[F²]=arcsin(L/T)/(2π). Thus

    V = E[h²] = [arcsin(L/T) + L/√(m(T+L))]/(πT).

In the two-block case the independent tied spreads have coefficients 5/6 and −1/6. The remaining linear term has coefficients (−1,−1,1,1)/6 and is independent of both spreads. In the isolated case the only tied spread has coefficient 5/6 and the other linear coefficients are (−1,−1,1/2,3/2)/6. The exact infinite-gap risks are therefore

    R_two = 26V/36 + 1/(9T),     R_isolated = 25V/36 + 1/(8T).

Multiplication by √(Tm) gives limits of 26/(36π√2) and 25/(36π√2) respectively as m/T tends to zero. A direct one-dimensional integral validates the formulas. At T=16384, m=4 the scaled predictions are 0.16982644 and 0.16357844. Across 20 separated-design rows the largest discrepancy from simulation is 1.79 reported simulation MCSEs. This checks the lower construction and does not establish a supremum bound. The corrected prefactor in round1/sharp.md is the one that agrees with this calculation.

## Negative MSE estimates

The original conditional cross-product estimates can be negative because their two conditional errors need not have the same sign. Retain all original rows. Clipping or taking absolute values biases estimates upward.

For the flat plug-in, the target vanishes. I integrated its conditional value by conditioning on the maximum outsider score for each pair. I then squared the result and integrated over three independent Helmert contrasts of S. Common shifts cancel. Tensor Gauss–Hermite quadrature used orders 12 then 20 on each contrast and 40 then 56 on the scalar outer integral. At T=16384, q=4 the result was 2.447420744×10⁻⁹ with order change 2.94×10⁻¹⁵. The original estimate −5.59769×10⁻⁸ (MCSE 3.31071×10⁻⁸) is 1.765 MCSEs below this reference. The largest mismatch across ten flat plug-in rows is 2.732 MCSEs at T=256, q=1. Order drift is a numerical diagnostic, without a certified error bound.

The original flat UMVU-risk estimates at T=256 and 4096, q=1, were also negative. A targeted repeat with 32,768 fresh panels and H=128 independent conditional replicates used mean(error)²−sample_variance(error)/H per panel. The estimates are 2.39338×10⁻⁵ (MCSE 8.87303×10⁻⁷) and 1.71552×10⁻⁶ (MCSE 2.76381×10⁻⁷). This repeat reused the original conditional score implementation. It addresses noise and cannot rule out a shared error.

## Apparent bias outlier

The T=256, q=4 two-block run (seed 74533) reproduced exactly, with mean error 0.00088569 (MCSE 0.00023545), or +3.762 MCSEs. On those same panels the independent infinite-gap formula gives 0.00087281 (0.00023521), leaving a paired residual 0.00001288 (0.00001075). The unusual mean follows the realized sample means. A fresh 1,200,000-panel repeat (seed 821902) gives 0.00008729 (0.00007478) and risk 0.00669605 (0.00001184) against 0.00670585 from the infinite-gap formula. This supports a sampling fluctuation explanation. Keep the original outlier visible, since the repeat was selected after inspecting results.

## Reproduce

Run from v7 with results/sharp.csv present, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0.

```sh
OPENBLAS_NUM_THREADS=1 python -B src/checksharp.py
OPENBLAS_NUM_THREADS=1 python -B src/checksharp_repeat.py
```

The programs write results/checksharp.csv and results/checksharp_repeat.csv. Both ran successfully. An exploratory interactive import from the v7 root initially lacked src on the search path. Adding PYTHONPATH=src fixed that check and the scripts above already resolve local imports directly.
