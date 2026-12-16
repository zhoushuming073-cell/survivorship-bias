"""V5 panel simulation. Reproduce from v5/; only generated panels in memory."""
import argparse
import csv
from itertools import product
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.signal import lfilter

SEED = 20261216
I = np.array([0,0,1])
J = np.array([1,2,2])
K = np.array([2,1,0])
DESIGNS = ('base','equal','swap','ar')
H = ('0','-1','1','2','fixed','3')


def cells():
    for t in (120,480,1920):
        for name in DESIGNS:
            hs = {'base':H,'equal':('0',),'swap':('0',),'ar':('0','1') if t<=480 else ()}[name]
            for h in hs:
                yield name,t,h,0
        if t==480:
            for h in ('0','fixed'):
                yield 'base',t,h,1


def params(name,t,h):
    sig = np.array({'equal':(.03,.045,.045),'swap':(.03,.09,.015)}.get(name,(.03,.015,.09)))
    d = .02 if h=='fixed' else float(h)*np.hypot(*sig[1:])/np.sqrt(t)
    return np.array([.04,d/2,-d/2]), sig, .4 if name=='ar' else 0.


def stream(key, role):
    name,t,h,rep = key
    return np.random.default_rng([SEED,DESIGNS.index(name),t,H.index(h),rep,role])


def draw(rng,mu,sig,rho,n,t):
    z = rng.standard_normal((n,t,3))
    if rho:
        z[:,1:] *= np.sqrt(1-rho**2)
        z = lfilter([1],[1,-rho],z,axis=1)
    return mu+z*sig


def select(s):
    # Drop the highest-index minimum; pair order 12,13,23.
    return np.argmin(s[...,::-1],axis=-1)


def contrast(g,idx):
    return np.take_along_axis(g,idx[...,None],axis=-1)[...,0]-g.mean(axis=-1)


def phi(x):
    return np.exp(-x*x/2)/np.sqrt(2*np.pi)


def cond(s,sig,n):
    """Finite-n RB kernel H; n>1, 1-lag, known standard deviations."""
    delta = s[...,I]-s[...,J]
    sd = np.hypot(sig[I],sig[J])
    b = sd*np.sqrt(1-1/n)
    return delta*(ndtr(delta/b)-.5) - sd**2/(n*b)*phi(delta/b)


def rb(s,sig,n):
    return contrast(cond(s,sig,n),select(s))


def random_screen(s,sig,t,scale,rng):
    eta = rng.standard_normal(s.shape)*sig*np.sqrt(scale/t)
    return contrast(cond(s-eta/scale,sig,t*scale/(1+scale)),select(s+eta))


def leakage_add(s,sig,t):
    x = s[:,0]-.5*(s[:,1]+s[:,2])
    h = np.sqrt(t)*(s[:,1]-s[:,2])/np.hypot(*sig[1:])
    v = x[:,None]/np.hypot(sig[0],sig[1:])
    prime = ndtr(v)-.5+v*phi(v)
    return (prime*sig[1:]**2).sum(axis=1)*phi(h)/(np.hypot(*sig[1:])*np.sqrt(t))


def projection(s,sig,t):
    """Outer projection over the simultaneous mean box and the probability simplex."""
    z = ndtri(1-.05/6)
    r = z*sig/np.sqrt(t)
    v = np.hypot(sig[I],sig[J])
    a = np.abs(s[:,I]-s[:,J])
    lo = np.maximum(0,a-r[I]-r[J])
    hi = a+r[I]+r[J]
    gl,gu = lo*(ndtr(lo/v)-.5),hi*(ndtr(hi/v)-.5)
    def q(i,sign):
        return ndtr(np.sqrt(t)*(s[:,i]-s[:,K]+sign*(r[i]+r[K]))/np.hypot(sig[i],sig[K]))
    pl = np.maximum(0,q(I,-1)+q(J,-1)-1)
    pu = np.minimum(q(I,1),q(J,1))
    p = np.clip(.5,pl,pu)
    rem = (.5+t/(t-1)*phi(1))*np.sum(v*np.sqrt(p*(1-p)/t),axis=1)
    # Max of convex / min of concave piecewise linear functions occurs at a vertex.
    lower = np.full(len(s), np.inf)
    upper = -lower
    for a,b,c in zip(I,J,K):
        for l,rhs in product((pl,pu),repeat=2):
            pv = np.zeros_like(s)
            pv[:,a],pv[:,b] = l[:,a],rhs[:,b]
            pv[:,c] = 1-pv[:,a]-pv[:,b]
            ok = (pv[:,c]>=pl[:,c]-1e-13)&(pv[:,c]<=pu[:,c]+1e-13)
            x,y = (pv-1/3)*gl,(pv-1/3)*gu
            lower[ok] = np.minimum(lower[ok],np.minimum(x,y).sum(axis=1)[ok])
            upper[ok] = np.maximum(upper[ok],np.maximum(x,y).sum(axis=1)[ok])
    if not np.all(np.isfinite(lower+upper)):
        raise ValueError('Infeasible simplex')
    return lower-rem,upper+rem,rem


def augmented(r):
    t = r.shape[1]
    d = r[...,I]-r[...,J]
    g = np.zeros_like(d,dtype=float)
    g[:,1:] = .5*np.sign(d[:,:-1])*d[:,1:]*t/(t-1)
    return np.concatenate([r,g],axis=2)


def draws(x,n,B,rng):
    """Circular block means using block prefix sums; all series share block starts."""
    m,t,p = x.shape
    length = round(n**(1/3))
    full,leftover = divmod(n,length)
    starts = rng.integers(t,size=(m,B,full+bool(leftover)),dtype=np.int32)
    accum = np.concatenate([np.zeros((m,1,p)),x,x[:,:length]],axis=1).cumsum(axis=1)
    blocks = accum[:,length:length+t]-accum[:,:t]
    ix = np.arange(m)
    sums = blocks[ix[:,None,None],starts[:,:,:full]].sum(axis=2)
    if leftover:
        tail = starts[:,:,-1]
        sums += accum[ix[:,None],tail+leftover]-accum[ix[:,None],tail]
    return sums/n


def experiment(key,R,B):
    name,t,h,rep = key
    mu,sig,rho = params(name,t,h)
    panel,large,small,light,heavy = [stream(key,j) for j in range(5)]
    parts = []
    for start in range(0,R,12):
        r = draw(panel,mu,sig,rho,min(12,R-start),t)
        x = augmented(r)
        s = x[:,:,:3].mean(axis=1)
        chosen = select(s)
        d = contrast(x[:,:,3:].mean(axis=1),chosen)
        boot = draws(x,t,B,large)
        freeze = contrast(boot[:,:,3:],np.broadcast_to(chosen[:,None],boot.shape[:2]))
        choice = select(boot[:,:,:3])
        replay = contrast(boot[:,:,3:],choice)
        mini = draws(x,int(t**.7),B,small)
        mchoice = select(mini[:,:,:3])
        mout = contrast(mini[:,:,3:],mchoice)
        out = dict(raw=d,replay=replay.mean(axis=1),corrected=2*d-replay.mean(axis=1),
                   mout=mout.mean(axis=1),p12=(chosen==0).astype(float),
                   replay_p12=(choice==0).mean(axis=1),mout_p12=(mchoice==0).mean(axis=1),
                   switch=(choice!=chosen[:,None]).mean(axis=1))
        for tag,b in [('freeze',freeze),('replay',replay)]:
            out[tag+'_lo'],out[tag+'_hi'] = np.quantile(b,[.025,.975],axis=1)
        if not rho:
            out['rb'] = rb(s,sig,t)
            out['plugin'] = out['rb']+leakage_add(s,sig,t)
            out['light'] = random_screen(s,sig,t,2/(t-2),light)
            out['heavy'] = random_screen(s,sig,t,1,heavy)
            out['box_lo'],out['box_hi'],out['radius'] = projection(s,sig,t)
        parts.append(out)
    return {k:np.concatenate([b[k] for b in parts]) for k in parts[0]}


def run(job):
    key,R,B,folder = job
    data = experiment(key,R,B)
    f = folder/('_'.join(map(str,key))+'.npz')
    np.savez(f,**data)
    return f.name


if __name__=='__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--scratch',type=Path,required=True)
    cli.add_argument('--workers',type=int,default=2)
    cli.add_argument('--smoke',action='store_true')
    args = cli.parse_args()
    args.scratch.mkdir(parents=True,exist_ok=True)
    R,B = (24,39) if args.smoke else (1200,499)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        jobs = [(key,R,B,args.scratch) for key in cells()]
        for file in pool.map(run,jobs):
            print(file,flush=True)
