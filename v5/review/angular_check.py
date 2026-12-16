"""Raw-panel diagnostic for the unknown-variance extension, independent of theory code."""
import csv
from itertools import combinations
from math import comb, sqrt, pi
from pathlib import Path

import numpy as np
from scipy.special import ndtr
from scipy.integrate import quad

# Extra review-only checks, not an extension of the pre-specified experiment.
CELLS = [(3,1,[.042,.005,-.009],[.018,.01,.08]),
         (4,3,[.052,.001,-.008],[.018,.012,.072]),
         (30,3,[.046,.002,.002,-.003],[.026,.02,.09,.07]),
         (120,1,[.04,0.,0.],[.03,.015,.09])]


def expected(mu,sig,lag,t,lam):
    # Integrate maximum score among all *outsiders*, not min of winning pair.
    n = len(mu)
    std = np.asarray(sig)*sqrt((1+lam)/t)
    total, mass = 0.,0.
    for i,j in combinations(range(n),2):
        outside = sorted(set(range(n))-{i,j})
        prob = 0.
        for a in outside:
            def integrand(z):
                x = mu[a]+z*std[a]
                w = ndtr((mu[i]-x)/std[i])*ndtr((mu[j]-x)/std[j])
                for k in outside:
                    if k!=a:
                        w *= ndtr((x-mu[k])/std[k])
                return w*np.exp(-.5*z*z)/sqrt(2*pi)
            prob += quad(integrand,-np.inf,np.inf,epsabs=1e-13,epsrel=1e-13)[0]
        d = mu[i]-mu[j]
        total += (prob-1/comb(n,2))*d*(ndtr(d*sqrt(lag)/np.hypot(sig[i],sig[j]))-.5)
        mass += prob
    np.testing.assert_allclose(mass,1,rtol=0,atol=1e-11)
    return total


def estimate(raw,lag,lam,endpoint):
    n,t,m = raw.shape
    cols = list(combinations(range(m),2))
    s = raw.mean(axis=1)
    a = (raw[:,0]-raw[:,1])/sqrt(2)
    d = (raw[:,0]+raw[:,1]-2*raw[:,2])/sqrt(6)
    b = sqrt(lam/t)
    c = 1/(t*b)
    screen = s+b*a
    u = s-c*a
    def weight(panel,i,j):
        selected=np.argpartition(panel,-2,axis=1)[:,-2:]
        return ((selected==i).any(axis=1)&(selected==j).any(axis=1))-1/len(cols)
    value = np.zeros(n)
    if endpoint:
        for i,j in cols:
            value += .5*np.abs(u[:,i]-u[:,j])*weight(screen,i,j)
            for p,q in ((i,j),(j,i)):
                z = (s[:,p]-u[:,q])/c
                alt = screen.copy()
                alt[:,p]=s[:,p]+b*z
                r = np.hypot(a[:,p],d[:,p])
                value -= weight(alt,i,j)*np.sqrt(np.clip((r-z)*(r+z),0,None))/(pi*c*lag)
    else:
        n_eff = t*lam/(1+lam)
        e = sqrt(1/lag-1/n_eff)
        v,w = u+e*d,u-d/(e*n_eff)
        for i,j in cols:
            value += .5*np.sign(v[:,i]-v[:,j])*(w[:,i]-w[:,j])*weight(screen,i,j)
    return value


if __name__=="__main__":
    with (Path(__file__).resolve().parents[1]/"theory"/"boundary_check.csv").open() as f:
        exact = {int(r["cell"]):float(r["fresh_randomized_truth"]) for r in csv.DictReader(f)}
    print("cell,regime,draws,target,estimate,mcse,z")
    for cell,(t,lag,mu,sig) in enumerate(CELLS):
        for endpoint in (True,False):
            # Interior uses twice the threshold variance, not twice the effective n.
            lam = lag/(t-lag)*(1 if endpoint else 2)
            target = expected(mu,sig,lag,t,lam)
            if endpoint:
                np.testing.assert_allclose(target,exact[cell],rtol=0,atol=1e-12)
            rng = np.random.default_rng([874013,cell,int(endpoint)])
            ys = [estimate(rng.normal(mu,sig,size=(2000,t,len(mu))),lag,lam,endpoint)
                  for _ in range(50)]
            y = np.concatenate(ys)
            se = y.std(ddof=1)/sqrt(y.size)
            print(cell,"boundary" if endpoint else "interior",y.size,target,y.mean(),se,
                  (y.mean()-target)/se,sep=",")

