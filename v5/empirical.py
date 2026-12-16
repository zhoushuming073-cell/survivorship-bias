"""V4-vintage KF49 industry mechanism check. No raw observations written."""
import argparse
import csv
import hashlib
import json
import sys
import zipfile
from decimal import Decimal
from pathlib import Path

import numpy as np
import pandas as pd

URL = 'https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/49_Industry_Portfolios_CSV.zip'


def load(path,repo):
    spec = json.loads((repo/'protocol-v4/data-manifest-v4.json').read_text())
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != spec['files']['raw_zip']['sha256']:
        raise ValueError('Not the frozen October 2026 archive. Do not silently replace it.')
    with zipfile.ZipFile(path) as z:
        if len(z.namelist())!=1:
            raise ValueError('Expected one CSV')
        lines = z.read(z.namelist()[0]).decode('latin1').splitlines()
    dates = pd.period_range(spec['balanced_start_date'],spec['balanced_end_date'],freq='M')
    keys = [d.strftime('%Y%m') for d in dates]
    data = {}
    for label,kind in [('VW','value'),('EW','equal')]:
        offset = next(i for i,l in enumerate(lines) if kind in l.lower() and 'monthly' in l.lower())
        names = [s.strip() for s in lines[offset+1].split(',')[1:]]
        if names!=spec['columns_ordered']:
            raise ValueError('Column names or order differ')
        rows,seen = [],[]
        for row in csv.reader(lines[offset+2:]):
            if not row or not row[0].strip().isdigit():
                break
            date = row[0].strip()
            if keys[0]<=date<=keys[-1]:
                values = [Decimal(s.strip())*100 for s in row[1:]]
                if any(v!=int(v) or v in (-9999,-99900) for v in values):
                    raise ValueError('Sentinel or non-bp return in balanced period')
                rows.append([int(v) for v in values])
                seen.append(date)
        arr = np.asarray(rows,dtype=np.int64)
        if seen!=keys or list(arr.shape)!=spec['balanced_shape']:
            raise ValueError('Dates, continuity or shape differ')
        data[label] = arr
    return data,names,keys,dict(url=URL,sha256=digest,bytes=path.stat().st_size,
                header=lines[0],first=keys[0],last=keys[-1],months=len(keys),
                columns=names,units='input percent / integer bp internally / decimal output',
                missing_in_used_window=0,panels=['VW','EW'])


def screen(x,k):
    return np.argsort(-x,axis=-1,kind='stable')[...,:k]


def signals(r,lag):
    cs = np.concatenate([np.zeros_like(r[:1]),r.cumsum(axis=0)])
    return cs[lag:-1]-cs[:-lag-1]


def active(s,y,idx):
    """s,y are evaluation-date by industry matrices, idx is draws by k."""
    k = idx.shape[1]
    m = k//2
    scores = s.T[idx].transpose(0,2,1)
    pay = y.T[idx].transpose(0,2,1)
    cutoff = np.partition(scores,k-m,axis=-1)[:,:,k-m:k-m+1]
    hi = scores>cutoff
    eq = scores==cutoff
    wt = (hi+eq*((m-hi.sum(2,keepdims=True))/eq.sum(2,keepdims=True)))/m
    return (wt*pay).sum(2)-pay.mean(2)


def circular_counts(t,block,b,rng):
    starts = rng.integers(t,size=(b,(t+block-1)//block))
    idx = ((starts[:,:,None]+np.arange(block))%t).reshape(b,-1)[:,:t]
    return np.bincount((idx+t*np.arange(b)[:,None]).ravel(),minlength=b*t).reshape(b,t)


def study(r,names,dates,k,lag,panel,B,uniform):
    t = len(r)
    score = r.sum(0)
    pool = screen(score,k)
    ordered = np.sort(score)[::-1]
    cutoff = ordered[k-1]-ordered[k]
    s,y = signals(r,lag), r[lag:]/10000
    control = uniform(s,y,K=k,m=k//2,side='top')[0]
    def by_pool(idx):
        return active(s,y,idx)-control
    base = by_pool(pool[None,:])[0]
    split = dates.index('199701')
    formed = screen(r[:split].sum(0),k)
    hindsight = screen(r[split:].sum(0),k)
    forward,post = by_pool(np.stack([formed,hindsight]))[:,split-lag:].mean(1)
    level = dict(panel=panel,K=k,L=lag,T=t,screen=' '.join(names[i] for i in pool),
                 cutoff_total_bp=int(cutoff),cutoff_mean_bp=cutoff/t,
                 D=base.mean(),G_control=control.mean(),G_screened=base.mean()+control.mean(),
                 D_formed_forward=forward,D_eval_screen=post,eval_difference=post-forward,
                 formed=' '.join(names[i] for i in formed),
                 eval_pool=' '.join(names[i] for i in hindsight))
    boot = []
    for block in (6,12,24):
        # Same calendar draws across panels and K within a length.
        rng = np.random.default_rng([20261216,49,block])
        counts = circular_counts(t,block,B,rng)
        sums = counts@r
        idx = screen(sums,k)
        overlap = np.isin(idx,pool).sum(1)
        order = np.sort(sums,axis=1)
        fx = counts[:,lag:]@base/(t-lag)
        rr = np.empty(B)
        for start in range(0,B,32):
            z = slice(start,start+32)
            rr[z] = (counts[z,lag:]*by_pool(idx[z])).sum(1)/(t-lag)
        row = dict(panel=panel,K=k,L=lag,block=block,B=B,
                   cutoff_tie=np.mean(order[:,-k]==order[:,-k-1]),
                   replacement=np.mean(1-overlap/k),any_change=np.mean(overlap<k),
                   paired_sd=(rr-fx).std(ddof=1))
        for name,values in [('fixed',fx),('replay',rr)]:
            row[name+'_mean'] = values.mean()
            row[name+'_lo'],row[name+'_hi'] = np.quantile(values,[.025,.975])
            row[name+'_sd'] = values.std(ddof=1)
        boot.append(row)
    return level,boot


def run(path,repo,out,smoke=False):
    sys.path.insert(0,str(repo.resolve()))
    from src.exact_bp_signals_v4 import analytical_hypergeom_long_only_mean as uniform
    panels,names,dates,meta = load(path,repo)
    bridge = pd.read_csv(repo/'results-v4/tables/d1_kf49_exact_paired_boot_v4.csv')
    levels,draws = [],[]
    for name,r in panels.items():
        for k,lag in [(2,1),(15,3)]:
            level,bs = study(r,names,dates,k,lag,name,39 if smoke else 1999,uniform)
            if k==15:
                line = bridge[(bridge.panel=='KF49_'+name)&(bridge.selection_mode=='sum')&
                              (bridge.K==k)&(bridge.strategy=='LO-MOM')&(bridge.block_len==12)]
                old = line.D_ann_pct.item()/1200
                np.testing.assert_allclose(level['D'],old,rtol=0,atol=1e-13)
                level['v4_decimal']=old
            levels.append(level)
            draws.extend(bs)
    out.mkdir(parents=True,exist_ok=True)
    for fn,rows in [('kf_levels',levels),('kf_blocks',draws)]:
        pd.DataFrame(rows).to_csv(out/(fn+'.csv'),index=False,float_format='%.12g')
    (out/'kf_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--repo',type=Path,default=Path(__file__).resolve().parents[1])
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--smoke',action='store_true')
    a = p.parse_args()
    run(a.archive,a.repo,a.out,a.smoke)
