"""Independent finite-T integration of the N=3, K=2, L=1 Gaussian LO-MOM contrast.

No V5 estimator, data parser or simulation helper is imported. All returns
are decimal. R is the correlation matrix of a stationary common-rho AR(1).
The program integrates the winner-screen statistic itself, not its limit.
"""
import argparse
import csv
from math import atan, exp, fsum, pi, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, quad_vec
from scipy.special import ndtr


def oracle(T, mu, sigma, rho=0.):
    """Return E[G(top two) - (G12+G13+G23)/3], plus probability checks."""
    mu = np.asarray(mu, dtype=float)
    sig = np.asarray(sigma, dtype=float)
    if T < 2 or int(T) != T or mu.shape != (3,) or sig.shape != (3,):
        raise ValueError("Three series with T>=2 are required")
    if abs(rho) >= 1 or not np.all(sig > 0) or not np.isfinite([mu, sig]).all():
        raise ValueError("Require positive SDs and a stationary finite model")
    # b = R @ ones(T)/T, q = ones(T)' R ones(T)/T^2.
    sums = np.cumsum(np.power(float(rho), np.arange(T)))
    b = (sums + sums[::-1] - 1) / T
    q = b.mean()
    # Only the first entry for iid series; the other dates are identical.
    if rho == 0:
        b = b[:2]
    out = {}
    masses, active, baseline, errors = [], [], [], []
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        tag = f"{i+1}{j+1}"
        a, d = sig[i]**2, sig[j]**2
        v, delta = a + d, mu[i] - mu[j]
        sx = sqrt(q * v)
        sk = sqrt(q * (sig[k]**2 + a*d/v))
        sp = np.sqrt(v * (1 - b[:-1]**2 / q))
        c = v * (rho - b[1:] * b[:-1] / q)
        # For the unselected pair, adjacent returns have covariance rho*v.
        g = delta * (ndtr(delta/sqrt(v)) - .5) + rho*sqrt(v/(2*pi))*exp(-delta**2/(2*v))

        def integrand(z):
            # Condition on sample mean difference x = delta + sx*z.
            # Given x, previous and current differences have conditional
            # means m, previous SD sp and covariance c. The residual pair
            # level in the two sample means is independent of that entire
            # difference process by Gaussianity and common time covariance.
            m = delta + b * (sx*z/q)
            u = m[:-1] / sp
            payoff = np.mean(m[1:] * (ndtr(u)-.5) + c/sp * np.exp(-u*u/2)/sqrt(2*pi))
            # Probability that the third asset loses to both.
            lower = min(mu[i] + a/v*sx*z, mu[j] - d/v*sx*z)
            win = ndtr((lower - mu[k])/sk)
            return exp(-z*z/2)/sqrt(2*pi) * np.array([win, win*payoff, payoff])

        # Include both the Gaussian bulk and the cusp where x=0. The
        # absolute error estimate from QUADPACK-style integration is NOT
        # a rigorous bound and is unrelated to Monte Carlo uncertainty.
        cusp = -delta/sx
        knots = [-6., 0., 6.] + ([cusp] if -12 < cusp < 12 else [])
        (p, s, check), err = quad_vec(integrand, -np.inf, np.inf,
                                      points=sorted(set(knots)), epsabs=1e-12, epsrel=1e-12)
        if abs(check - g) > 1e-11 or not (0 <= p <= 1 + 1e-12):
            raise RuntimeError(f"Unscreened pair check failed for {tag}")
        out.update({"p"+tag:p, "g"+tag:g, "weighted"+tag:s})
        masses.append(p)
        active.append(s)
        baseline.append(g)
        errors.append(err)
    if abs(fsum(masses) - 1) > 1e-11:
        raise RuntimeError("Pair probabilities do not sum to one")
    out.update(theta=fsum(active) - fsum(baseline)/3, err=fsum(errors))
    return out


def cases():
    for T in (120, 480, 1920):
        for design, sigma, rho, hs in (
                ("base", (.03,.015,.09), 0., ("0","-1","1","2","3","fixed")),
                ("equal", (.03,.045,.045), 0., ("0",)),
                ("swap", (.03,.09,.015), 0., ("0",)),
                ("ar", (.03,.015,.09), .4, ("0","1") if T <= 480 else ())):
            for h in hs:
                gap = .02 if h == "fixed" else float(h)*np.hypot(*sigma[1:])/sqrt(T)
                mu = (.04, gap/2, -gap/2)
                yield design, T, h, rho, gap, mu, sigma


def grid():
    for design, T, h, rho, gap, mu, sigma in cases():
        r = oracle(T,mu,sigma,rho)
        fresh = fsum((r['p'+ij]-1/3)*r['g'+ij] for ij in ('12','13','23'))
        yield dict(design=design,T=T,h=h,rho=rho,gap=gap,**r,fresh=fresh,reuse=r['theta']-fresh)


def fresh_grid():
    """Independent check: integrate the score of the *loser* for randomized iid screens."""
    for design, T, h, rho, gap, mu, sigma in cases():
        if rho != 0:
            continue
        for name, tau2 in (('none',0.),('critical',1/(T-1)),('near',2/(T-2)),('unit',1.)):
            sd = np.asarray(sigma) * sqrt((1+tau2)/T)
            p, g = {}, {}
            for i,j,k in ((0,1,2),(0,2,1),(1,2,0)):
                def density(z):
                    loser = mu[k]+z*sd[k]
                    return exp(-z*z/2)/sqrt(2*pi)*ndtr((mu[i]-loser)/sd[i])*ndtr((mu[j]-loser)/sd[j])
                pair = str(i+1)+str(j+1)
                p[pair], err = quad(density,-np.inf,np.inf,epsabs=1e-13,epsrel=1e-13)
                if err > 1e-10:
                    raise RuntimeError("Check loser integral")
                d = mu[i]-mu[j]
                g[pair] = d*(ndtr(d/np.hypot(sigma[i],sigma[j]))-.5)
            if abs(fsum(p.values())-1)>1e-11:
                raise RuntimeError("Loser mass check failed")
            fresh = fsum((p[ij]-1/3)*g[ij] for ij in p)
            yield dict(design=design,T=T,h=h,screen=name,tau2=tau2,
                       p12=p["12"],p13=p["13"],p23=p["23"],fresh=fresh)


def checks(rows):
    if len(rows) != 28:
        raise RuntimeError("Cell count changed")
    for t in (120,480,1920):
        tie = {r["design"]:r for r in rows if r["T"] == t and r["h"] == "0"}
        np.testing.assert_allclose(tie["base"]["theta"],tie["swap"]["theta"],rtol=0,atol=1e-12)
    # With all drifts and all SDs equal the three pair masses are equal,
    # but the same-panel contrast is NOT zero. The iid closed form follows
    # from Stein's identity applied to Phi(-|z|/sqrt(3)) inside the integral.
    for T in (2,17,480):
        exact = -3*.04*sqrt(2/T)/(2*pi)**1.5 * atan(sqrt(3)/(2*sqrt(T-1)))
        np.testing.assert_allclose(oracle(T,[.03]*3,[.04]*3)["theta"],exact,atol=1e-12,rtol=0)
    for rho in (0.,.4,-.3):
        np.testing.assert_allclose(oracle(17,[.03]*3,[.04]*3,rho)["p13"],1/3,atol=1e-12,rtol=0)
        mu, sig = np.array([.03,-.02,.02]), np.array([.06,.01,.05])
        expected = oracle(17,mu,sig,rho)["theta"]
        got = oracle(17,2*mu[::-1] + .08,2*sig[::-1],rho)["theta"]
        np.testing.assert_allclose(got,2*expected,atol=1e-12,rtol=0)


def write(rows, f):
    writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="optional CSV path; default stdout")
    parser.add_argument("--fresh", type=Path, help="optional randomized-screen CSV path")
    args = parser.parse_args()
    data = list(grid())
    checks(data)
    if args.fresh:
        more = list(fresh_grid())
        for r in more:
            if r["screen"] == "none":
                base = next(x for x in data if (x["design"],x["T"],x["h"])==(r["design"],r["T"],r["h"]))
                for key in ("fresh","p12","p13","p23"):
                    np.testing.assert_allclose(r[key],base[key],atol=1e-11,rtol=0)
        with args.fresh.open("w",newline="",encoding="utf-8") as f:
            write(more, f)
    if args.output:
        with args.output.open("w",newline="",encoding="utf-8") as out:
            write(data, out)
    else:
        write(data, sys.stdout)

