"""Independent integration, invariance and near-endpoint tests."""
import numpy as np
from math import sqrt,pi
from itertools import combinations
from optimal import circle, unbiased, known, plugin
from haar import calc

def dense(s,x,y,T,q,L,k,r,m=65536):
    t = ((np.arange(m)+.5)*2*pi/m)[:,None]
    n=T-q
    b,u,e=sqrt(n/(T*q)),sqrt(q/(T*n)),sqrt((T-L-q)/(L*n))
    c=x*np.cos(t)+y*np.sin(t)
    d=y*np.cos(t)-x*np.sin(t)
    a=np.argsort(-(s+b*c),axis=1)[:,:k]
    out=0.
    for sign in (1,-1):
        sig=s-u*c+sign*e*d
        pay=s-u*c-sign*d/(n*e) if e else s-u*c
        def value(ids):
            p=np.take_along_axis(pay,ids,axis=1)
            order=np.argsort(-np.take_along_axis(sig,ids,axis=1),axis=1)
            return np.take_along_axis(p,order[:,:r],axis=1).mean(1)-p.mean(1)
        out += (value(a)-np.mean([value(np.array([v])) for v in combinations(range(len(s)),k)],axis=0)).mean()/2
    if e==0:
        full,lead=calc(s[None,:],x[None,:],y[None,:],k,r,T,L)[0]
        out += (full-lead)/1e4
    return out

if __name__=='__main__':
    rng=np.random.default_rng(3120)
    for T,L,k,r,N in ((3,1,2,1,3),(8,3,3,2,4),(12,2,3,1,5)):
        s,x,y=rng.normal(size=(3,N))
        for q in (.3,T-L-.2,T-L):
            args=T,q,L,k,r
            ans=circle(s,x,y,*args)
            check=dense(s,x,y,*args)
            print('integral',args,'abs error',format(abs(ans-check),'.5g'))
            assert abs(ans-check)<.001
            a=.823
            np.testing.assert_allclose(ans,circle(s+1,x*np.cos(a)+y*np.sin(a),
                                    -x*np.sin(a)+y*np.cos(a),*args),atol=1e-10)
            np.testing.assert_allclose(ans,circle(s,x,-y,*args),atol=1e-10)
            p=rng.normal(size=(T,N))
            assert np.isfinite(unbiased(p,q,L,k,r))
            assert np.isfinite(unbiased(p,q,L,k,r,frames=3,seed=314))
            assert np.isfinite(plugin(p,q,L,k,r,band=(.2,2),seed=316))
            assert np.isfinite(known(s,np.eye(N),T,q,L,k,r,draws=3,seed=317))
        gap=abs(circle(s,x,y,T,T-L-1e-9,L,k,r)-ans)
        print('one-sided endpoint discrepancy',format(gap,'.5g'))
        assert gap<1e-5
    # T=3 the full circle conditions on all residual directions.
    p=rng.normal(size=(3,5))
    for q in (.7,2):
        np.testing.assert_allclose(unbiased(p,q,1,3,2),unbiased(p,q,1,3,2,frames=9,seed=318),atol=1e-10)
    print('PASS')

