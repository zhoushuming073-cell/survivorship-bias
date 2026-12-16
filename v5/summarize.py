"""Join trial outputs to independent quadrature and check truth by simulation."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

from simulate import cells,stream,params,rb,select,contrast,augmented,draw,cond


def se(x):
    return np.std(x,ddof=1)/np.sqrt(len(x))


def wilson(x):
    p,n,z = x.mean(),len(x),norm.ppf(.975)
    half = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))
    return (p+z*z/(2*n)+np.array([-half,half]))/(1+z*z/n)


def independent(key,smoke):
    """Use joint 3D score simulation for iid, unconditioned raw panels for AR."""
    name,t,h,_ = key
    mu,sig,rho = params(name,t,h)
    rng = stream(key,80)
    size = 1000 if smoke else (100000 if rho else 250000)
    if not rho:
        s = mu + sig*rng.standard_normal((size,3))/np.sqrt(t)
        d = rb(s,sig,t)
        # Simulate independently conditioned fresh payoffs, not a nearly
        # deterministic selected-population value with vanishing empirical SE.
        other = mu + sig*rng.standard_normal((size,3))/np.sqrt(t)
        fresh = contrast(cond(other,sig,t),select(s))
    else:
        ds,fs = [],[]
        for start in range(0,size,500):
            r = draw(rng,mu,sig,rho,min(500,size-start),t)
            m = augmented(r).mean(axis=1)
            choice = select(m[:,:3])
            ds.append(contrast(m[:,3:],choice))
            fresh_panel = draw(rng,mu,sig,rho,len(r),t)
            fs.append(contrast(augmented(fresh_panel).mean(axis=1)[:,3:],choice))
        d,fresh = np.concatenate(ds),np.concatenate(fs)
    return d,fresh


def score(x,target):
    e = x-target
    rmse = np.sqrt(np.mean(e**2))
    return dict(target=target,estimate=x.mean(),bias=e.mean(),bias_se=se(e),
                rmse=rmse,rmse_se=se(e**2)/(2*rmse),sd=x.std(ddof=1))


def summarize(scratch,ref,out,smoke):
    truth = pd.read_csv(ref/'truth.csv',dtype={'h':str}).set_index(['design','T','h'])
    noisy = pd.read_csv(ref/'fresh.csv',dtype={'h':str}).set_index(['design','T','h','screen'])
    metrics,cover,selects,paired,check,noise = [],[],[],[],[],[]
    for key in cells():
        name,t,h,rep = key
        q = truth.loc[key[:3]]
        f = scratch/('_'.join(map(str,key))+'.npz')
        with np.load(f) as z:
            d = dict(z)
        if any(not np.isfinite(x).all() or x.shape!=((24,) if smoke else (1200,)) for x in d.values()):
            raise ValueError('Invalid trial arrays')
        ident = dict(design=name,T=t,h=h,rep=rep)
        if not rep:
            y,yf = independent(key,smoke)
            check.append(dict(**ident,N=len(y),theta=q.theta,sim=y.mean(),se=se(y),
                              z=(y.mean()-q.theta)/se(y),fresh=q.fresh,fresh_sim=yf.mean(),
                              fresh_se=se(yf),fresh_z=(yf.mean()-q.fresh)/se(yf),integration_err=q.err))
        for method in ('raw','replay','mout','corrected','rb','plugin'):
            if method not in d:
                continue
            for label,target in [('same',q.theta),('fresh',q.fresh)]:
                if method=='plugin' and label=='same':
                    continue
                mse_diff = (d[method]-target)**2-(d['raw']-target)**2
                metrics.append(dict(**ident,method=method,parameter=label,**score(d[method],target),
                                    mse_minus_raw=mse_diff.mean(),paired_se=se(mse_diff)))
        metrics.append(dict(**ident,method='replay_minus_raw',parameter='reuse',
                            **score(d['replay']-d['raw'],q.reuse)))
        for method,level in [('light','near'),('heavy','unit')]:
            if method in d:
                new = noisy.loc[(*key[:3],level)]
                noise.append(dict(**ident,method=method,tau2=new.tau2,**score(d[method],new.fresh),
                                  hard_target=q.fresh,shift=new.fresh-q.fresh,
                                  bias_vs_hard=d[method].mean()-q.fresh))
        hits,spans = {},{}
        for method in ('freeze','replay','box'):
            if method+'_lo' not in d:
                continue
            lo,hi = d[method+'_lo'],d[method+'_hi']
            w = hi-lo
            if np.min(w)<0:
                raise ValueError('Interval endpoints reversed')
            spans[method] = w
            hits[method] = hit = ((lo<=q.theta)&(hi>=q.theta)).astype(float)
            wl,wu = wilson(hit)
            cover.append(dict(**ident,method=method,theta=q.theta,hits=int(hit.sum()),N=len(hit),
                              coverage=hit.mean(),coverage_se=se(hit),wilson_lo=wl,wilson_hi=wu,
                              width=w.mean(),width_se=se(w),miss_low=(q.theta<lo).mean(),
                              miss_high=(q.theta>hi).mean()))
        diff = hits['replay']-hits['freeze']
        width = spans['replay']-spans['freeze']
        paired.append(dict(**ident,delta_coverage=diff.mean(),paired_se=se(diff),
                           delta_width=width.mean(),width_se=se(width)))
        stat = dict(**ident,oracle_p12=q.p12)
        for var in ('p12','replay_p12','mout_p12','switch'):
            x = d[var]
            stat[var],stat[var+'_se'],stat[var+'_sd'] = x.mean(),se(x),x.std(ddof=1)
        selects.append(stat)
    out.mkdir(exist_ok=True,parents=True)
    for name,table in [('estimators',metrics),('coverage',cover),('weights',selects),
                       ('paired',paired),('oracle_check',check),('randomized',noise)]:
        pd.DataFrame(table).to_csv(out/(name+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--scratch',type=Path,required=True)
    cli.add_argument('--ref',type=Path,default=Path(__file__).parent/'review')
    cli.add_argument('--out',type=Path,required=True)
    cli.add_argument('--smoke',action='store_true')
    a = cli.parse_args()
    summarize(a.scratch,a.ref,a.out,a.smoke)
