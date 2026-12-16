"""Exploratory endpoint check, independent of V5's calibration and truth code."""
from itertools import combinations
from pathlib import Path
from math import pi, sqrt
import csv
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

ROOT = 73107133
BATCH, REPEAT = 10000, 40
# (T, L, means, standard deviations): all candidates and outsiders are random.
CELLS = [
    (3, 1, [.042, .005, -.009], [.018, .01, .08]),
    (4, 3, [.052, .001, -.008], [.018, .012, .072]),
    (30, 3, [.046, .002, .002, -.003], [.026, .02, .09, .07]),
    (120, 1, [.04, .0, .0], [.03, .015, .09]),
]
def phi(x):
    return np.exp(-.5*x*x)/sqrt(2*pi)

def exact(mu, sig, pairs, outsiders, t, lag):
    # Selection noise variance fraction lag/(t-lag), hence effective screen size t-lag.
    sd = sig/sqrt(t-lag)
    p = []
    g = []
    err = 0.
    for (i,k), out in zip(pairs, outsiders):
        mass = 0.
        for a,b in ((i,k),(k,i)):
            def integrand(z):
                y = mu[a]+sd[a]*z
                val = phi(z)*ndtr((mu[b]-y)/sd[b])
                for j in out:
                    val *= ndtr((y-mu[j])/sd[j])
                return val
            prob, e = quad(integrand, -np.inf, np.inf, epsabs=1e-13, epsrel=1e-13)
            mass += prob
            err += e
        p.append(mass)
        d = mu[i]-mu[k]
        g.append(d*(ndtr(sqrt(lag)*d/np.hypot(sig[i],sig[k]))-.5))
    assert abs(sum(p)-1) < 1e-10
    return (np.asarray(p)-1/len(p)) @ g, err

def run(cell_id, t, lag, means, std):
    mu,sig = np.asarray(means),np.asarray(std)
    pairs = list(combinations(range(len(mu)),2))
    outsiders = [[l for l in range(len(mu)) if l not in j] for j in pairs]
    truth, err = exact(mu,sig,pairs,outsiders,t,lag)
    rng = np.random.default_rng([ROOT,cell_id])
    lam = lag/(t-lag)
    b,c = sqrt(lam/t), 1/sqrt(t*lam)
    uniform = 1/len(pairs)
    draws = []
    for _ in range(REPEAT):
        z0,C,D = rng.standard_normal((3,BATCH,len(mu))) * sig
        S = mu+z0/sqrt(t)
        A,U = S+b*C,S-c*C
        R2 = C*C+D*D
        half = np.zeros(BATCH)
        known = np.zeros(BATCH)
        unknown = np.zeros(BATCH)
        for (i,k),out in zip(pairs,outsiders):
            M = A[:,out].max(axis=1)
            ind = np.minimum(A[:,i],A[:,k]) > M
            half += (ind-uniform)*np.abs(U[:,i]-U[:,k])*.5
            x = S[:,i]-S[:,k]
            v = sig[i]**2+sig[k]**2
            # Conditional on U_i-U_k=0, both A scores share this Gaussian residual.
            lo = np.minimum(S[:,i]+lam*sig[i]**2*x/v,S[:,k]-lam*sig[k]**2*x/v)
            prob = ndtr((lo-M)/(b*sig[i]*sig[k]/sqrt(v)))
            known += v/lag * phi(x/(c*sqrt(v)))/(c*sqrt(v)) * (prob-uniform)
            # Uses no population means or variances.
            for a,o in ((i,k),(k,i)):
                za = C[:,o]+(S[:,a]-S[:,o])/c
                win = np.minimum(S[:,a]+b*za,A[:,o]) > M
                unknown += (win-uniform)*np.sqrt(np.maximum(R2[:,a]-za**2,0))/(pi*c*lag)
        draws.append(np.column_stack((half-known,half-unknown,half)))
    all_draws = np.concatenate(draws,axis=0)
    for values,name in zip(all_draws.T,("known_partial","unknown_angular","omit_correction")):
        avg = values.mean()
        se = values.std(ddof=1)/sqrt(len(values))
        yield [cell_id,len(mu),t,lag,name,len(values),truth,avg,avg-truth,se,(avg-truth)/se,err]

if __name__ == "__main__":
    rows = [row for cid,cell in enumerate(CELLS) for row in run(cid,*cell)]
    with Path(__file__).with_name("boundary_check.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow("cell,N,T,L,method,draws,fresh_randomized_truth,estimate,error,mcse,z_error,sum_quad_probability_error_estimates".split(","))
        w.writerows(rows)
    for row in rows:
        print(row[:5], "z = %.3f" % row[-2])

