"""Known I, K=2: independent conditional replicates estimate risk of exact integrals.
Every replicate uses the same observed mean, with independent auxiliary draws.
No sample sizes proportional to T are needed. Run from v7/ with Python 3.12.
"""
import csv
from itertools import combinations
from math import comb, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

def phi(z):
    return np.exp(-.5*z*z)/sqrt(2*pi)

def target(mu,q,L):
    # For each top pair integrate over the lower of its two outer scores.
    total = mass = 0.
    for i,j in combinations(range(len(mu)),2):
        p = 0.
        for k,l in ((i,j),(j,i)):
            gaps = np.array([(mu[k]-mu[t])*sqrt(q) for t in range(len(mu)) if t not in (i,j)])
            def density(z):
                return phi(z)*ndtr((mu[l]-mu[k])*sqrt(q)-z)*ndtr(gaps+z).prod()
            p += quad(density,-12,12,epsabs=1e-14,epsrel=1e-12)[0]
        mass += p
        d = mu[i]-mu[j]
        total += (p-1/comb(len(mu),2))*d*(ndtr(d*sqrt(L/2))-.5)
    assert abs(mass-1)<1e-10
    return total

def scores(s,x,z,q,L,T):
    # X drives the inner score, Z the extra screening randomization.
    b,c = sqrt((T-q)/(T*q)),sqrt((T-L)/(T*L))
    rho = min(1.,1/(T*b*c))
    def outer(u):
        return s+b*(rho*u+sqrt(1-rho*rho)*z)
    def top2(v):
        return v>=np.partition(v,-2,axis=1)[:,[-2]]
    u = s-c*x
    pool = top2(outer(x))
    sim = top2(s+z/sqrt(q))  # one draw for the plug-in integral
    a = 1/comb(s.shape[1],2)
    lead = plugin = corr = 0.
    for i,j in combinations(range(s.shape[1]),2):
        h = s[:,i]-s[:,j]
        lead += ((pool[:,i]&pool[:,j])-a)*abs(u[:,i]-u[:,j])/2
        plugin += ((sim[:,i]&sim[:,j])-a)*h*(ndtr(h*sqrt(L/2))-.5)
        y = h/(sqrt(2)*c)
        shifted = x.copy()
        step = .5*(h/c-x[:,i]+x[:,j])
        shifted[:,i] += step
        shifted[:,j] -= step
        chosen = top2(outer(shifted))
        corr += sqrt(2)/(L*c)*phi(y)*((chosen[:,i]&chosen[:,j])-a)
    return np.stack((lead-corr,lead,plugin),axis=1)

def run(mu,T,m,q,seed,n=120000):
    L = T-m
    psi = target(mu,q,L)
    rng = np.random.default_rng(seed)
    prod = []
    err = []
    for k in range(n//5000):
        s = mu + rng.normal(size=(5000,len(mu)))/sqrt(T)
        def draw():
            return scores(s,rng.normal(size=s.shape),rng.normal(size=s.shape),q,L,T)-psi
        f,g = draw(),draw()
        prod.append(f*g)
        err.append((f+g)/2)
    prod, err = map(np.vstack,(prod,err))
    assert len(prod)==n
    res = dict(N=len(mu),T=T,L=L,q=q,m=m,seed=seed,n=n,target=psi)
    for name,arr in zip(('umvu','omit','plugin'),prod.T):
        res[name+'_mse']=arr.mean()
        res[name+'_se']=arr.std(ddof=1)/sqrt(n)
    res['umvu_bias']=err[:,0].mean()
    res['bias_se']=err[:,0].std(ddof=1)/sqrt(n)
    res['scaled']=res['umvu_mse']*sqrt(T*m)
    res['scaled_se']=res['umvu_se']*sqrt(T*m)
    return res

if __name__=='__main__':
    rows=[]
    for k,(name,v) in enumerate([('two_blocks',[12,12,0,0]),('isolated',[12,12,0,-12]),('flat',[0]*4)]):
        for j,T in enumerate((64,256,1024,4096,16384)):
            for q in (1,4):
                row=run(np.array(v,dtype=float),T,4,q,74519+100*k+10*j+q)
                rows.append(dict(design=name,**row))
    with open('results/sharp.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

