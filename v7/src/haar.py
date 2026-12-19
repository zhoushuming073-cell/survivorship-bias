"""Exploratory conditional-risk audit at q=T-L, in bp. No data dependencies.
Run OPENBLAS_NUM_THREADS=1 python src/haar.py from the v7 directory.
calc and the design/Gram-Schmidt recipe adapt the supplied bias_v6_rotation.py.
Fixed references for Cells 0-3, S1, S2 are from the endpoint rows of
v6-revision/reproduction/out/{original_4cells,supplementary_n5k3}_paired_risk.csv
at 9d3c255db87409cfcbf0648d482223350c2f98a3. The other references are new.
"""
from concurrent.futures import ProcessPoolExecutor
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from itertools import combinations
from math import comb, pi
PANELS, PAIRS, BATCH = 50000, 16, 500
SEED = 7227021
D3 = ([.04, 0, 0], [.03, .015, .09])
D4 = ([.04, .012, .008, -.005], [.025, .055, .032, .08])
D5 = ([.045, .02, .008, .007, -.02], [.03, .047, .028, .075, .038])
# name, means and scales, k, r, T, L, rho, reference, archived QMC check
DESIGNS = [
    ('C0', D3, 2, 1, 120, 1, 0., 36.45573460220331, 36.45644214311552),
    ('C1', D4, 3, 1, 7, 2, .35, 26.796230205378965, 26.79622359558645),
    ('C2', D4, 3, 2, 7, 2, .35, 6.536090551249018, 6.534255279980257),
    ('C3', D5, 4, 2, 8, 3, .65, -26.822727693163454, -26.809770978607553),
    ('S1', D5, 3, 2, 8, 3, .65, -20.52135748985529, -20.52690847754619),
    ('S2', D5, 3, 2, 8, 3, -.35, -14.75616626792603, -14.753281625805228),
    ('Equal', ([0.]*5, D5[1]), 3, 2, 8, 3, .65, 0., None),
    ('SmallT', ([0.]*5, D5[1]), 3, 2, 3, 2, .65, 0., None),
    ('Near', ([.001,0.,-.0005], [.05]*3), 2, 1, 120, 20, 0., None, None),
    ('Example', ([.014,.011,0.], [.05]*3), 2, 1, 120, 20, 0., None, None),
]

def calc(S, X, Y, k, r, T, L):
    """Evaluate the unknown-covariance endpoint and the omitted-facet control in bp.
 Use rank counts for the uniform benchmark and the two algebraic roots for ties.
 """
    n = S.shape[1]
    c = np.sqrt((T - L) / (L * T))
    b = 1 / (c * T)
    C = comb(n, k)
    A = S + b * X
    U = S - c * X
    idx = np.argsort(-A, axis=1)[:, :k]
    us = np.sort(np.take_along_axis(U, idx, axis=1), axis=1)
    # Conditional ranks count all uniform K-subsets without enumerating them.
    w = [sum((comb(m, j) * comb(n - 1 - m, k - 1 - j) for j in range(r))) / (C * r) - 1 / n for m in range(n)]
    base = us[:, -r:].mean(1) - us.mean(1) - (np.sort(U)[:, ::-1] * w).sum(1)
    adj = np.zeros(len(U))
    counts = np.array([comb(h, r - 1) * comb(n - 2 - h, k - 1 - r) / C for h in range(n - 1)])
    # Sum the facet correction over all candidate pairs.
    for i, j in combinations(range(n), 2):
        g = X[:, i] - X[:, j]
        z = Y[:, i] - Y[:, j]
        x = (S[:, i] - S[:, j]) / c
        h = g * g + z * z
        ok = np.where(x * x < h)[0]
        x = x[ok]
        g = g[ok]
        z = z[ok]
        h = h[ok]
        y = np.sqrt(h - x * x)
        for s in [-1, 1]:
            xr = (X[ok] * (x * g - s * y * z)[:, None] + Y[ok] * (x * z + s * y * g)[:, None]) / h[:, None]
            ar = S[ok] + b * xr
            ur = S[ok] - c * xr
            pool = ar >= np.partition(ar, n - k, axis=1)[:, [n - k]]
            higher = ur > ur[:, [i]]
            higher[:, [i, j]] = False
            facet = pool[:, i] & pool[:, j] & ((higher & pool).sum(1) == r - 1)
            adj[ok] += y * (facet - counts[higher.sum(1)]) / (2 * pi * c * r * L)
    return np.column_stack((base - adj, base)) * 10000.0

def reference(mu, sd, q, L):
    """Independent N=3,K=2,r=1. Condition on the scalar score of the excluded asset."""
    total = 0.
    mass = 0.
    for i, j in combinations(range(3), 2):
        l = 3-i-j
        def kernel(z):
            a = (mu[i]-mu[l])*np.sqrt(q)-sd[l]*z
            b = (mu[j]-mu[l])*np.sqrt(q)-sd[l]*z
            return ndtr(a/sd[i])*ndtr(b/sd[j])*np.exp(-z*z/2)/np.sqrt(2*pi)
        p, err = quad(kernel, -np.inf, np.inf, epsabs=2e-13, epsrel=2e-13)
        assert err < 1e-12
        mass += p
        d = mu[i]-mu[j]
        g = d*(ndtr(np.sqrt(L)*d/np.hypot(sd[i],sd[j]))-.5)
        total += (p-1/3)*g
    assert abs(mass-1) < 1e-12
    return 1e4*total

def normalize(x):
    return x/np.linalg.norm(x, axis=-1, keepdims=True)

def draw(index):
    name, (mu,sd), k,r,T,L,rho,theta,check = DESIGNS[index]
    n = len(mu)
    if theta is None:
        theta = reference(mu,sd,T-L,L)
    if name == 'C0':
        # Convergence of archived finite-order quadrature can be slow.
        check = reference(mu,sd,T-L,L)
    sigma = np.outer(sd,sd) * rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
    chol = np.linalg.cholesky(sigma)
    rng = np.random.Generator(np.random.PCG64([SEED,index]))
    vals = []
    for start in range(0,PANELS,BATCH):
        m = min(BATCH,PANELS-start)
        # Orthogonal coordinates of one panel. Neither estimator sees mu or Sigma.
        S = rng.standard_normal((m,n))@chol.T/np.sqrt(T)+mu
        R = rng.standard_normal((m,T-1,n))@chol.T
        shape = (m,PAIRS,T-1)
        a = normalize(rng.standard_normal(shape))
        b = rng.standard_normal(shape)
        b = normalize(b-(a*b).sum(-1,keepdims=True)*a)
        x,y = ((z@R).reshape(-1,n) for z in (a,b))
        u = calc(np.repeat(S,PAIRS,axis=0),x,y,k,r,T,L)
        vals.append(u.reshape(m,PAIRS,2))
    v = np.concatenate(vals)
    assert np.isfinite(v).all()
    common = dict(design=name,index=index,N=n,K=k,r=r,T=T,L=L,rho=rho,
                  target_bp=theta,check_bp=check,panels=PANELS,H=PAIRS)
    return summarize(v,theta,check,common)

def mcse(z):
    return z.std(axis=0,ddof=1)/len(z)**.5

def summarize(v,theta,check,common):
    h = v.shape[1]
    z = v.mean(1)
    e = v-theta
    w = v.var(1,ddof=1)
    # The ordered off-diagonal average is a panel contribution to the limit risk.
    limit = (e.sum(1)**2-(e**2).sum(1))/(h*(h-1))
    np.testing.assert_allclose(limit, (z-theta)**2-w/h, atol=1e-8)
    np.testing.assert_allclose(limit+w, (e**2).mean(1), atol=1e-8)
    out = []
    for d in (1,4,h,np.inf):
        loss = limit+w/d
        risk = loss.mean(0)
        rmse = np.sqrt(risk)
        # Sample variance across panels of the h-average, adjusted for pair count.
        sd = np.sqrt(z.var(0,ddof=1)+w.mean(0)*(1/d-1/h))
        diff = loss[:,0]-loss[:,1]
        row = dict(common,pairs=d)
        for j,label in enumerate(('corrected','omit')):
            metrics = dict(mean_bp=z[:,j].mean(),bias_bp=z[:,j].mean()-theta,
                           mcse_mean_bp=mcse(z[:,j]),sd_bp=sd[j],
                           mse_bp2=risk[j],mcse_mse_bp2=mcse(loss[:,j]),
                           rmse_bp=rmse[j],mcse_rmse_bp=mcse(loss[:,j])/(2*rmse[j]),
                           within_bp2=w[:,j].mean(),mcse_within_bp2=mcse(w[:,j]))
            row.update({label+'_'+k:v for k,v in metrics.items()})
        row.update(delta_mse_bp2=diff.mean(),paired_mcse_delta_mse_bp2=mcse(diff),
                   delta_rmse_bp=rmse[0]-rmse[1],
                   paired_mcse_delta_rmse_bp=mcse(loss[:,0]/(2*rmse[0])-loss[:,1]/(2*rmse[1])),
                   delta_mse_at_check_bp2=None if check is None else
                       diff.mean()-2*(check-theta)*(z[:,0]-z[:,1]).mean())
        out.append(row)
    return out

if __name__ == '__main__':
    with ProcessPoolExecutor(max_workers=3) as executor:
        records = list(executor.map(draw,range(len(DESIGNS))))
    with Path('results/haar.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=records[0][0].keys(),lineterminator='\n')
        writer.writeheader()
        for rows in records:
            writer.writerows(rows)
