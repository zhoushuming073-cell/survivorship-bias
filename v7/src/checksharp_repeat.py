"""Follow-up of originally negative UMVU risk rows and the largest bias z-score."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from checksharp import ndtr,phi,save
from sharp import scores

def run(case):
    T,q,seed,n,H,flat = case
    mu=np.array([0.,0.,0.,0.] if flat else [12.,12.,0.,0.])
    L=T-4
    k=np.sqrt(4/L)
    rng=np.random.default_rng(seed)
    values=[]
    batch=min(5000,32768//H)
    assert n%batch==0
    for _ in range(n//batch):
        s=mu+rng.normal(size=(batch,4))/np.sqrt(T)
        if H==2: # exact simulation call ordering for original seed replay
            def draw():
                return scores(s,rng.normal(size=s.shape),rng.normal(size=s.shape),q,L,T)[:,0]
            err=np.column_stack([draw(),draw()])+4
        else:
            S=np.repeat(s,H,axis=0)
            err=scores(S,rng.normal(size=S.shape),rng.normal(size=S.shape),q,L,T)[:,0].reshape(batch,H)
        e=err.mean(1)
        risk=e**2-err.var(1,ddof=1)/H
        def h(d):
            x=np.sqrt(T/2)*d
            return np.sqrt(2/T)*(x*(ndtr(x/k)-.5)-phi(x/k)/k)
        if flat:
            values.append(np.stack([e,risk]))
        else:
            frozen=-(s[:,0]+s[:,1]-s[:,2]-s[:,3]-24)/6+(5*h(s[:,0]-s[:,1])-h(s[:,2]-s[:,3]))/6
            values.append(np.stack([e,risk,frozen,e-frozen]))
    out=dict(design='flat' if flat else 'two_blocks',T=T,q=q,seed=seed,n=n,H=H)
    for name,row in zip(['bias','mse','frozen_bias','residual'],np.hstack(values)):
        out[name]=row.mean()
        out[name+'_mcse']=row.std(ddof=1)/np.sqrt(n)
    return out

if __name__=='__main__':
    cases=[(256,4,74533,120000,2,False),(256,4,821902,1200000,2,False),
           (256,1,821903,32768,128,True),(4096,1,821904,32768,128,True)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        save('checksharp_repeat',list(pool.map(run,cases)))
