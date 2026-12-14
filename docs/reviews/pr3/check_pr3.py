"""Run from the repository root at b445a6c. Requires Python 3, NumPy, SciPy, pandas.
Only reads previously submitted CSVs. Does not import the authors' research code.
"""
from pathlib import Path
from math import comb, sqrt, pi, log
import numpy as np
import pandas as pd
from scipy.integrate import quad_vec
from scipy.special import ndtr
from scipy.stats import beta, norm
from scipy.optimize import root

tables = Path("results-v2/tables")


def delta(n, ks, p, theta):
    """Integrate uncentered moments above the (N-K)th order statistic."""
    k = np.asarray(ks)
    c = np.array([0., theta])
    w = np.array([1-p, p])

    def integrand(y):
        z = y-c
        f = np.exp(-z*z/2)/sqrt(2*pi)
        q = ndtr(-z)
        mass = w @ q
        first = w @ (c*q+f)
        second = w @ ((1+c*c)*q+(y+c)*f)
        diff = second/mass-(first/mass)**2-(1+p*(1-p)*theta**2)
        return diff*(w @ f)*beta.pdf(w @ ndtr(z), n-k, k+1)

    # Only used for the bounded parameter grid below. Tail truncation
    # at 12 standard deviations is numerical, not an interval proof.
    return quad_vec(integrand, -12, theta+12, points=[0, theta/2, theta],
                    epsabs=1e-11, epsrel=1e-12)[0]


def limit(n, k, p):
    """High-signal coefficient of the selected sample variance minus population variance."""
    return sum(comb(n, j)*p**j*(1-p)**(n-j)*j*(k-j)/(k*(k-1))
               for j in range(k)) - p*(1-p)


def holm_count(p):
    p = np.sort(np.asarray(p))
    assert np.isfinite(p).all()
    return int((np.maximum.accumulate(p*np.arange(len(p), 0, -1)) < .05).sum())


def main():
    c = pd.read_csv(tables/'c1_finite_n_exact_full_k.csv')
    for t, sub in c[c.K < c.N].groupby("T"):
        k = sub.K.to_numpy()
        assert np.array_equal(k, np.arange(2, 100))
        bp = delta(100, k, .05, 4*sqrt(t))*(k-1)/k*.05**2/t*1e4
        err = np.max(np.abs(bp-sub.D_lmom_exact_bp.to_numpy()))
        print("T", t, "max error in bp", err, "sign changes after K", k[:-1][bp[1:]*bp[:-1]<0])
        print("K=98,99:", bp[-2:])
        assert err < 1e-8
    for n,p in [(3,.40),(4,.40),(4,.05),(50,.05)]:
        k = np.arange(2,n)
        h = np.array([limit(n,int(i),p) for i in k])
        v = delta(n,k,p,50.)/50**2
        print("N,p",n,p,"limit range",h.min(),h.max(),"theta=50 normalized range",v.min(),v.max())
    assert np.isclose(limit(3,2,.4),-.024)
    assert np.isclose(limit(4,3,.4),-.0096)
    approx = sqrt(2*log(.95*100/1.5262))/(sqrt(.05*.95)-.05)
    print("theta approximation N=100",approx,"vs 14.2291, relative error",approx/14.2291-1)
    # Local tangency only. The derivative of the conditional variance
    # vanishes when it equals the squared conditional mean excess.
    def equations(pair):
        y,t = pair
        w = np.array([.95,.05])
        c = np.array([0.,t])
        z = y-c
        q = ndtr(-z)
        f = norm.pdf(z)
        mean = w @ (c*q+f)/(w@q)
        v = w @ ((1+c*c)*q+(y+c)*f)/(w@q)-mean**2
        return [v-1-.05*.95*t**2, v-(mean-y)**2]

    tangent = root(equations, [1.,4.2])
    assert tangent.success and max(abs(tangent.fun))<1e-8
    print("Local tangency (y,theta)",tangent.x)
    ks = np.arange(2,50)
    v = delta(50,ks,.05,4*sqrt(12))
    print("N=50, T=12, min Delta_V",v.min())
    phase = pd.read_csv(tables/'c2_finite_n_phase_diagram.csv')
    print(phase.regime.value_counts().to_string())
    boundary = pd.read_csv(tables/'c2b_fixed_r_extinction_boundary.csv')
    cut = boundary[(boundary.p==.05)&(boundary.r==1)].set_index("N").theta_crit_2nd
    plotted = phase[(phase.p==.05)&(phase.theta<=21.5)].copy()
    expected = np.where(plotted.theta<4.02,0,np.where(plotted.theta<plotted.N.map(cut),2,1))
    mask = (plotted.n_internal_crossings!=expected)
    print("Figure 2 mismatches at plotted N knots",int(mask.sum()),"of",len(plotted))
    print(plotted.loc[mask,['N','theta','regime']].to_string(index=False))
    cost = pd.read_csv(tables/'d4_kf49_paired_selection_modes.csv')
    w = cost.pivot(index=['panel','selection_mode','K','L','strategy'],
                   columns='tc_bps',values='D_ann_pct')
    dif = (w[30]-w[0]).abs()
    print("D4, >0.04 pp",int((dif>.04).sum()),len(dif),"max",dif.max(),dif.idxmax())
    print("D4 subset, max",dif.loc["KF49_VW",:,15,3,:].max())
    x = pd.read_csv('results/tables/emp_kf49_main_and_sensitivity.csv')
    y = x[x.K!=49].copy()
    y['p'] = 2*norm.sf(abs(y.ts_nw_tstat))
    print("Holm stored/grouped nonstructural/global",int((x.ts_nw_pval_holm<.05).sum()),
          sum(holm_count(z.p) for _,z in y.groupby(['panel','period','strategy'])),holm_count(y.p))
    d = pd.read_csv(tables/'d2_kf49_three_tier_uncertainty.csv')
    d = d[d.block_len==12]
    for a,b in [('tier2_boot_ci95_lo','tier2_boot_ci95_hi'),('tier3_ci95_lo','tier3_ci95_hi')]:
        print(a,"exclude zero",int((d[a]*d[b]>0).sum()),"of",len(d))
    print("100/100 exact binomial 95% lower bound",beta.ppf(.025,100,1))


if __name__ == "__main__":
    main()
