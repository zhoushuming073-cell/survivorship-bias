"""Additional diagnostic after R3. Direct circle versus raw split, plus two-point certificates."""
from concurrent.futures import ProcessPoolExecutor
from math import sqrt
import numpy as np
from scipy.special import ndtr
from optimal import circle, active
from haar import reference
import csv

def angular(slack):
    rng=np.random.default_rng(731949)
    T,L,k,r=3,1,2,1
    q=T-L-slack
    n=T-q
    mu=np.array([1.,.3,0.])
    sd=np.array([1.,1.,2.])
    s,x,y=rng.normal(size=(3,5000,3))*sd
    s=s/sqrt(T)+mu
    ref=reference(mu,sd,q,L)/10000
    v=np.array([circle(si,xi,yi,T,q,L,k,r) for si,xi,yi in zip(s,x,y)])
    w=None
    if slack:
        u=s-sqrt(q/(T*n))*x
        e=sqrt(slack/(L*n))
        w=np.array([active(ai,bi,k,r)@pi for ai,bi,pi in zip(s+sqrt(n/(T*q))*x,u+e*y,u-y/(n*e))])
    loss=(v-ref)**2
    raw=(w-ref)**2 if slack else None
    return dict(slack=slack,q=q,target=ref,panels=len(s),mean=v.mean(),mcse=v.std(ddof=1)/sqrt(len(v)),
                mse=loss.mean(),mse_se=loss.std(ddof=1)/sqrt(len(v)),raw_mse=raw.mean() if slack else None,
                raw_mse_se=raw.std(ddof=1)/sqrt(len(v)) if slack else None)

def two_point():
    for T in (64,256,1024,4096,16384,65536,262144):
        for value in (1.,2.):
            # mu± separated only in coordinate two. Total variation is exact.
            sd=np.array([1.,1.,value])
            pts=[reference(np.array([1.,t/sqrt(T),0.]),sd,T-1,1)/1e4 for t in (-.5,.5)]
            gap=pts[1]-pts[0]
            lower=gap**2*2*ndtr(-.5)/8
            yield dict(T=T,sd3=value,minus=pts[0],plus=pts[1],gap=gap,risk_lower=lower)

def save(name,rows):
    with open('results/'+name+'.csv','w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

if __name__=='__main__':
    save('witness',list(two_point()))
    with ProcessPoolExecutor(3) as ex:
        save('edge',list(ex.map(angular,[1.,.1,.001,.000001,0.])))

