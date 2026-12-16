"""Finite-sample calibration at the exact information boundary, no market data."""
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from math import pi,sqrt
from pathlib import Path
import argparse
import csv

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc

SEED = 20261217
CELLS = [
    (2,1,120,1,[.04,0,0],[.03,.015,.09],0.),
    (3,1,7,2,[.04,.012,.008,-.005],[.025,.055,.032,.080],.35),
    (3,2,7,2,[.04,.012,.008,-.005],[.025,.055,.032,.080],.35),
    (4,2,8,3,[.045,.02,.008,.007,-.02],[.03,.047,.028,.075,.038],.65),
]


def configuration(idx):
    k,r,t,l,mu,sd,rho = CELLS[idx]
    mu,sd=np.array(mu),np.array(sd)
    pos=np.arange(len(mu))
    cov=sd[:,None]*rho**np.abs(pos[:,None]-pos)*sd
    return k,r,t,l,mu,cov


def subsets(n,k):
    return np.array(list(combinations(range(n),k)))


def weights(a,all_sub,k):
    # exact tie rule: lower index wins; selected pool encoded by Boolean masks
    n=a.shape[1]
    idx=np.argsort(-a,axis=1,kind='stable')[:,:k]
    masks=(1<<idx).sum(1)
    all_masks=(1<<all_sub).sum(1)
    return (masks[:,None]==all_masks)-1/len(all_sub)


def payoff(v,w,all_sub,r):
    scores=v[:,all_sub]
    i=np.argsort(-scores,axis=-1,kind='stable')[...,:r]
    y=np.take_along_axis(w[:,all_sub],i,axis=-1).mean(-1)
    return y-w[:,all_sub].mean(-1)


def model_estimate(s,c,d,k,r,t,l,lam,at_boundary):
    """No covariance matrix is supplied to the estimator."""
    n=s.shape[1]
    subs=subsets(n,k)
    ratio=sqrt(lam/t)
    inv=sqrt(1/(lam*t))
    a,u=s+ratio*c,s-inv*c
    pw=weights(a,subs,k)
    if not at_boundary:
        m=t*lam/(1+lam)
        extra=sqrt(1/l-1/m)
        return np.sum(pw*payoff(u+extra*d,u-d/(m*extra),subs,r),axis=1),None
    uncorrected=np.sum(pw*payoff(u,u,subs,r),axis=1)
    correction=np.zeros(len(s))
    for i,j in combinations(range(n),2):
        ix=np.where(np.any(subs==i,axis=1)&np.any(subs==j,axis=1))[0]
        rest=np.array([[a for a in subs[u] if a not in (i,j)] for u in ix],dtype=int)
        g,z=c[:,i]-c[:,j],d[:,i]-d[:,j]
        x=(s[:,i]-s[:,j])/inv
        radius=np.hypot(g,z)
        ok=np.where(np.abs(x)<radius)[0]
        b=x[ok]/radius[ok]
        phase=np.arctan2(z[ok],g[ok])
        height=radius[ok]*np.sqrt((1-b)*(1+b))
        width=np.arccos(b)
        mass=np.zeros(len(ok))
        for orient in (-1,1):
            alpha=phase+orient*width
            c_rot=c[ok]*np.cos(alpha)[:,None]+d[ok]*np.sin(alpha)[:,None]
            a_rot=s[ok]+ratio*c_rot
            u_rot=s[ok]-inv*c_rot
            tie=(u_rot[:,i]+u_rot[:,j])*.5
            facet=(u_rot[:,rest]>tie[:,None,None]).sum(-1)==r-1
            mass+=(weights(a_rot,subs,k)[:,ix]*facet).sum(1)
        correction[ok]+=height*mass/(2*pi*inv*r*l)
    return uncorrected-correction,uncorrected


def split_qmc(idx,regime,seed_role,nscrambles,power):
    """Direct fresh payoff experiment: QMC draws independently split rank information."""
    k,r,t,l,mu,cov=configuration(idx)
    n=len(mu)
    sub=subsets(n,k)
    chol=np.linalg.cholesky(cov)
    lam=l/(t-l)*(1 if regime=='end' else 2)
    # Ceiling/floor-free fresh target. Ranking probabilities, evaluated against true means.
    # Integrate E[w_out] and E[g_in] *separately* rather than sample their rare product.
    sa=np.empty((nscrambles,len(sub)))
    gv=np.empty_like(sa)
    for j in range(nscrambles):
        for stage,(co,store) in enumerate([((1+lam)/t,sa),(1/l,gv)]):
            sampler=qmc.Sobol(d=n,scramble=True,
                     seed=np.random.default_rng([SEED,idx,seed_role,j,stage]))
            z=ndtri(sampler.random_base2(power))@chol.T
            v=mu+sqrt(co)*z
            if stage==0:
                store[j]=weights(v,sub,k).mean(0)
            else:
                store[j]=payoff(v,np.broadcast_to(mu,v.shape),sub,r).mean(0)
    vals=(sa*gv).sum(1)
    return vals.mean(),vals.std(ddof=1)/sqrt(nscrambles)


def evaluate(job):
    idx,regime,small=job
    k,r,t,l,mu,cov=configuration(idx)
    lam=l/(t-l)*(1 if regime=='end' else 2)
    n=len(mu)
    draws=12000 if small else 240000
    oracle,ref_se=split_qmc(idx,regime,40+(regime!='end'),6 if small else 12,12 if small else 16)
    chol=np.linalg.cholesky(cov)
    rng=np.random.default_rng([SEED,idx,int(regime!='end')])
    results=[]
    for start in range(0,draws,6000):
        s,c,d = rng.standard_normal((3,min(draws-start,6000),n))@chol.T
        results.append(model_estimate(mu+s/sqrt(t),c,d,k,r,t,l,lam,regime=='end'))
    out=[]
    for i,label in enumerate(['corrected','omit_facet']):
        if i and regime!='end':
            continue
        vals=np.concatenate([r[i] for r in results])
        se=vals.std(ddof=1)/sqrt(len(vals))
        out.append(dict(cell=idx,N=n,K=k,r=r,T=t,L=l,regime=regime,lambda_ratio=lam,
              method=label,n=len(vals),fresh=oracle,ref_se=ref_se,estimate=vals.mean(),
              mcse=se,err=vals.mean()-oracle,z=(vals.mean()-oracle)/np.hypot(se,ref_se),
              sd=vals.std(ddof=1)))
    return out


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--workers',type=int,default=2)
    cli.add_argument('--smoke',action='store_true')
    a=cli.parse_args()
    jobs=[(j,typ,a.smoke) for j in range(len(CELLS)) for typ in ('end','interior')]
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        rows=[row for rs in ex.map(evaluate,jobs) for row in rs]
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)


if __name__=='__main__':
    main()
