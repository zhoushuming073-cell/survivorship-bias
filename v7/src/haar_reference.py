"""Check targets independently by Gaussian ranking, independent streams per stage.
Run OPENBLAS_NUM_THREADS=1 python -B src/haar_reference.py > results/haar_reference.csv.
Only simulations for the policy oracle use true mu and Sigma.
"""
import csv
from itertools import combinations, permutations
import sys
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from haar import DESIGNS, reference

SEED, SCRAMBLES, POWER = 7227022, 24, 16

def ranking_tables(n,k,r,mu):
    """Tabulate for each full ranking its outer pool and payoffs in all inner pools."""
    pools = list(combinations(range(n),k))
    order = list(permutations(range(n)))
    code = np.arange(n)
    base = n**code
    decoder = np.full(n**n,-1)
    decoder[np.array(order)@base] = np.arange(len(order))
    outer = np.zeros((len(order),len(pools)))
    pay = np.zeros_like(outer)
    for j,perm in enumerate(order):
        outer[j,pools.index(tuple(sorted(perm[:k])))] = 1
        for h,v in enumerate(pools):
            held = [i for i in perm if i in v][:r]
            pay[j,h] = mu[held].mean()-mu[list(v)].mean()
    return base,decoder,outer,pay

def compute(index):
    name,(mu,sd),k,r,T,L,rho,theta,_ = DESIGNS[index]
    n = len(mu)
    if theta is None:
        theta = reference(mu,sd,T-L,L)
    mu = np.array(mu)
    chol = np.linalg.cholesky(np.outer(sd,sd)*rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n))))
    base,decoder,outer,pay = ranking_tables(n,k,r,mu)
    def counts(j,stage,t):
        seed = np.random.default_rng([SEED,index,j,stage])
        u = qmc.Sobol(d=n,scramble=True,rng=seed,bits=52).random_base2(POWER)
        score = ndtri(u)@chol.T/np.sqrt(t)+mu
        assert np.isfinite(score).all()
        codes = decoder[np.argsort(-score)@base]
        return np.bincount(codes,minlength=len(pay))/len(u)
    estimates = []
    for j in range(SCRAMBLES):
        p = counts(j,0,T-L)@outer
        g = counts(j,1,L)@pay
        estimates.append(1e4*((p-1/len(p))@g))
    return name,theta,np.mean(estimates),np.std(estimates,ddof=1)/np.sqrt(SCRAMBLES),np.mean(estimates)-theta

if __name__ == '__main__':
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['design','reference_bp','new_rqmc_bp','new_rqmc_mcse_bp','new_rqmc_minus_reference_bp'])
    for i in range(len(DESIGNS)):
        w.writerow(compute(i))
