"""Cross-implementation checks; never imports production or V4 source.

Inputs: original KF49 zip, v5/out CSVs, and the private scratch arrays that
simulate.py regenerates. No new raw market data or panel files are written.
"""
import argparse
import csv
from hashlib import sha256
from itertools import combinations, product
from math import comb, ceil, pi, sqrt
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.special import erf
from scipy.stats import norm

PI = (2*pi)**-.5
PAIRS = [(0,1),(0,2),(1,2)]
SEED = 20261216
HERE = Path(__file__).resolve().parent


def check(got, expected, tol=1e-12):
    np.testing.assert_allclose(got, expected, rtol=0, atol=tol, equal_nan=False)


def rows(p):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def full_scores(payoffs, scores):
    """Indices via sorting rather than reversed argmin; explicit uniform contrasts."""
    pick = np.argsort(-scores, axis=-1, kind="stable")[...,2]
    val = np.take_along_axis(payoffs,(2-pick)[...,None],axis=-1)[...,0]
    return val-payoffs.sum(axis=-1)/3, pick


def bmean(x, size, rng):
    """Direct sampling of calendar indices vs prefix sums, for one outer panel."""
    length = round(size**(1/3))
    starts = rng.integers(len(x), size=(499,ceil(size/length)), dtype=np.int32)
    idx = (starts[:,:,None] + np.arange(length)) % len(x)
    return x[idx.reshape(499,-1)[:,:size]].mean(1)


def box(s,sig,t):
    """Direct extremization over g corners + greedy mass allocation, not vertex enumeration."""
    rad = norm.isf(.05/6)*sig/sqrt(t)
    pmin,pmax,ggrid,bound = [],[],[],0.
    for i,j in PAIRS:
        k = 3-i-j
        lo,hi = [],[]
        for a in (i,j):
            scale = np.hypot(sig[a],sig[k])/sqrt(t)
            r = rad[a]+rad[k]
            lo.append(norm.cdf((s[a]-s[k]-r)/scale))
            hi.append(norm.cdf((s[a]-s[k]+r)/scale))
        pmin.append(max(0,sum(lo)-1))
        pmax.append(min(hi))
        p = min(pmax[-1], max(.5,pmin[-1]))
        v = np.hypot(sig[i],sig[j])
        bound += v*sqrt(p*(1-p)/t)*(.5+t/(t-1)*norm.pdf(1))
        d = abs(s[i]-s[j])
        ggrid.append([x*(norm.cdf(x/v)-.5) for x in (max(0,d-rad[i]-rad[j]),d+rad[i]+rad[j])])
    bounds=[]
    for g in product(*ggrid):
        for order in (np.argsort(g),np.argsort(g)[::-1]):
            p = np.array(pmin,float)
            for a in order:
                p[a] += min(1-p.sum(),pmax[a]-p[a])
            check(p.sum(),1.)
            bounds.append((p-1/3)@g)
    return min(bounds)-bound,max(bounds)+bound,bound


def rerun(scratch):
    """All raw panels and randomized estimates; all draws for two cells plus first 2 elsewhere."""
    files = sorted(scratch.glob("*.npz"))
    if len(files)!=30:
        raise ValueError("Expected the full 30-run design with two seed replicates")
    nraw = nboot = nbox = 0
    for f in files:
        design,tt,h,rep = f.stem.split('_')
        t = int(tt)
        key = [SEED, ["base","equal","swap","ar"].index(design), t,
               ["0","-1","1","2","fixed","3"].index(h), int(rep)]
        panel, big, small, light, heavy = [np.random.default_rng(key+[n]) for n in range(5)]
        sig = np.array((.03,.015,.09))
        if design=="swap":
            sig = sig[[0,2,1]]
        if design=="equal":
            sig[1:] = .045
        gap = .02 if h=="fixed" else float(h)*np.linalg.norm(sig[1:])/sqrt(t)
        mu = [.04,gap/2,-gap/2]
        with np.load(f) as handle:
            z = {k:handle[k] for k in handle.files}
        if len(z["raw"])!=1200:
            raise ValueError("Not a full experiment")
        for start in range(0,1200,40):
            chunk = slice(start,start+40)
            x = panel.normal(size=(40,t,3))
            if design=="ar":
                for time in range(1,t):
                    x[:,time] = .4*x[:,time-1]+sqrt(.84)*x[:,time]
            x = x*sig + mu
            s = x.sum(1)/t
            v = np.zeros_like(x)
            for c,(i,j) in enumerate(PAIRS):
                winner = np.where(x[:,:-1,i]>x[:,:-1,j],x[:,1:,i],x[:,1:,j])
                v[:,1:,c] = (winner-(x[:,1:,i]+x[:,1:,j])/2)*t/(t-1)
            raw, drop = full_scores(v.mean(1),s)
            check(raw,z["raw"][chunk])
            check((drop==2).astype(float),z["p12"][chunk])
            nraw += len(raw)
            if design!="ar":
                for label,tau2,rng in (("rb",0.,None),("light",2/(t-2),light),("heavy",1.,heavy)):
                    delta = 0 if rng is None else rng.normal(size=s.shape)*sig*sqrt(tau2/t)
                    means = s if rng is None else s-delta/tau2
                    invn = (1 if rng is None else 1+1/tau2)/t
                    hpair=[]
                    for i,j in PAIRS:
                        var = sig[i]**2+sig[j]**2
                        a = means[:,i]-means[:,j]
                        b = sqrt(var*(1-invn))
                        hpair.append(a*.5*erf(a/(sqrt(2)*b)) - var*invn/b*PI*np.exp(-.5*(a/b)**2))
                    value,_ = full_scores(np.array(hpair).T,s+delta)
                    check(value,z[label][chunk])
                if start==0:
                    for k in range(4):
                        check(box(s[k],sig,t),[z[c][k] for c in ("box_lo","box_hi","radius")])
                        nbox += 1
            for j in range(40):
                idx = start+j
                if not ((design in ("base","ar") and t==120 and h=="0") or idx<2):
                    break
                data = np.concatenate([x[j],v[j]],axis=1)
                u = bmean(data,t,big)
                w = bmean(data,int(t**.7),small)
                replay, loser = full_scores(u[:,3:],u[:,:3])
                frozen = u[:,5-drop[j]]-u[:,3:].mean(1)
                mout, mloser = full_scores(w[:,3:],w[:,:3])
                for a,b in [("replay",replay.mean()),("corrected",2*raw[j]-replay.mean()),
                            ("switch",(loser!=drop[j]).mean()),("mout",mout.mean()),
                            ("replay_p12",(loser==2).mean()),("mout_p12",(mloser==2).mean())]:
                    check(b,z[a][idx])
                for a,b in (("freeze",frozen),("replay",replay)):
                    check(np.percentile(b,[2.5,97.5]),[z[a+"_lo"][idx],z[a+"_hi"][idx]])
                nboot += 1
    print(f"checks passed: {nraw} raw panels, {nboot} x 499 paired + m-out draws, {nbox} projection boxes")


def uniform(r,s,k):
    """Enumerate every K=2 pair; exact combinatorial weights and averaging over equal ranks for K=15."""
    y = r[len(r)-len(s):]
    n = y.shape[1]
    if k==2:
        out = np.zeros(len(s))
        for i,j in combinations(range(n),2):
            out += np.sign(s[:,i]-s[:,j])*(y[:,i]-y[:,j])*.5
        return out/comb(n,2)
    m = k//2
    weights = np.array([sum(comb(i,j)*comb(n-1-i,k-1-j) for j in range(m))
                         for i in range(n)])/comb(n,k)/m
    check(weights.sum(),1.)
    def avg(z,q):
        vals,rank = np.unique(-z,return_inverse=True)
        tie_y = np.bincount(rank,weights=q)/np.bincount(rank)
        return np.dot(weights,tie_y[np.sort(rank)])-q.mean()
    return np.array([avg(z,q) for z,q in zip(s,y)])


def selected(r,s,idx):
    # Weights by number strictly ahead and total tied. No floating rounding of signals.
    y = r[len(r)-len(s):,idx]
    u = s[:,idx]
    m = len(idx)//2
    val = np.zeros(len(s))
    for j,a in enumerate(u.T):
        ahead = (u>a[:,None]).sum(1)
        ties = (u==a[:,None]).sum(1)
        val += np.clip((m-ahead)/ties,0,1)*y[:,j]/m
    return val-y.mean(1)


def industry(archive,out):
    if sha256(archive.read_bytes()).hexdigest()!="13935b0f6e099f8c37561e111a9c4c4e8658b9be53e52db540f96ff3c8c1522e":
        raise ValueError("Cannot compare a different KF49 archive")
    with ZipFile(archive) as z:
        lines=z.read("49_Industry_Portfolios.csv").decode('latin1').splitlines()
    dates = [str(1969+m//12)+f"{m%12+1:02d}" for m in range(6,694)]
    blocks = rows(out/"kf_blocks.csv")
    levels = rows(out/"kf_levels.csv")
    if len(blocks)!=12 or len(levels)!=4:
        raise ValueError("Missing empirical configurations")
    for panel,offset in (("VW",11),("EW",1219)):
        names = np.array([x.strip() for x in lines[offset].split(",")[1:]])
        vals = [x.split(",") for x in lines[offset+1:offset+1205] if x[:6] in dates]
        if [x[0] for x in vals]!=dates:
            raise ValueError("Dates are not complete")
        r = np.rint(np.array([x[1:] for x in vals],float)*100).astype(np.int64)
        if r.shape!=(688,49) or np.isin(r,[-9999,-99900]).any():
            raise ValueError("Unexpected matrix")
        t = len(r)
        split = dates.index("199701")
        for k,L in ((2,1),(15,3)):
            row = next(x for x in levels if x["panel"]==panel and int(x["K"])==k)
            signals = np.array([r[a-L:a].sum(0) for a in range(L,t)])
            ctrl = uniform(r,signals,k)
            def pool(v):
                return np.lexsort((np.arange(49),-v.sum(0)))[:k]
            for subset,key,metric,a in [(r,"screen","D",0),(r[:split],"formed","D_formed_forward",split-L),
                                       (r[split:],"eval_pool","D_eval_screen",split-L)]:
                picked=pool(subset)
                if " ".join(names[picked])!=row[key]:
                    raise ValueError("Different industry screen")
                cross = selected(r,signals,picked)-ctrl
                check(cross[a:].mean()/10000,float(row[metric]))
            check(ctrl.mean()/10000,float(row["G_control"]))
            if k==15:
                check(float(row["D"]),float(row["v4_decimal"]))
                continue
            orig=pool(r)
            def by_pair(i,j):
                pay = .5*np.sign(r[:-1,i]-r[:-1,j])*(r[1:,i]-r[1:,j])-ctrl
                return np.r_[0,pay]/(t-1)/10000
            fixed = by_pair(*orig)
            for block in (6,12,24):
                b = next(x for x in blocks if x['panel']==panel and int(x['K'])==k and int(x["block"])==block)
                rng = np.random.default_rng([SEED,49,block])
                fvals, rvals, changes = [],[],[]
                for _ in range(1999):
                    starts = rng.integers(t,size=ceil(t/block))
                    idx = (starts[:,None]+np.arange(block)).ravel()[:t]%t
                    x=pool(r[idx])
                    changes.append(1-len(set(orig)&set(x))/2)
                    fvals.append(fixed[idx].sum())
                    rvals.append(by_pair(*x)[idx].sum())
                check(np.mean(changes),float(b["replacement"]))
                check(np.std(np.subtract(rvals,fvals),ddof=1),float(b["paired_sd"]))
                for key,data in (("fixed",fvals),("replay",rvals)):
                    check([np.mean(data), np.std(data,ddof=1), *np.percentile(data,[2.5,97.5])],
                          [float(b[key+"_"+a]) for a in ("mean","sd","lo","hi")])
    print("checks passed: four KF49 levels, eight split evaluations, six K=2 x 1999 block replays")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--scratch",type=Path,required=True)
    p.add_argument("--out",type=Path,default=HERE.parent/"out")
    args=p.parse_args()
    industry(args.archive,args.out)
    rerun(args.scratch)

