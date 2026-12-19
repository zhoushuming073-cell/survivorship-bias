"""Statistical procedures for archive arrays of shape (T,N). Native units.
T>=3, 1<=r<K<N. Finite disjoint-pair average attains the unbiased rate.
The Haar integral gives exact UMVU. Finite random approximations retain noise.
"""
from math import comb, sqrt, atan2, acos, pi, sin, cos
from itertools import combinations
import numpy as np
from haar import calc

def active(a,b,k,r):
    """F = screened active weights minus the uniform control's active weights."""
    n = len(a)
    pool = np.argsort(-a,kind="stable")[:k]
    out = np.zeros(n)
    out[pool] -= 1/k
    out[pool[np.argsort(-b[pool],kind="stable")[:r]]] += 1/r
    for m,i in enumerate(np.argsort(-b,kind="stable")):
        out[i] += 1/n - sum(comb(m,j)*comb(n-1-m,k-1-j)
                             for j in range(r))/(r*comb(n,k))
    return out

def roots(s,x,y):
    """Angles where two coordinates of s+x cos(t)+y sin(t) tie."""
    for i,j in combinations(range(len(s)),2):
        a,b = x[i]-x[j],y[i]-y[j]
        d = s[j]-s[i]
        amp = np.hypot(a,b)
        if abs(d)<amp:
            phi,alpha = atan2(b,a),acos(d/amp)
            for sign in (-1,1):
                yield (phi+sign*alpha)%(2*pi)

def circle(s,x,y,T,q,L,k,r):
    """Interior integral over both orientations. Endpoint averages the leading term too. Near a machine-scale slack use higher precision."""
    n = T-q
    if q<=0 or q>T-L or not 1<=L<T or not 1<=r<k<len(s):
        raise ValueError("infeasible ranking design")
    adj = 0.
    if q==T-L:
        corrected, omitted = calc(s[None,:],x[None,:],y[None,:],k,r,T,L)[0]/1e4
        adj = omitted-corrected
    b,u,e = sqrt(n/(T*q)),sqrt(q/(T*n)),sqrt(((T-L)-q)/(L*n))
    cuts = [0.,2*pi,*roots(s,b*x,b*y)]
    for sign in (1,-1):
        cuts.extend(roots(s,-u*x+sign*e*y,-u*y-sign*e*x))
    cuts.sort()
    ans = 0.
    for low,high in zip(cuts,cuts[1:]):
        if high<=low:
            continue
        t = (low+high)/2
        c,d = x*cos(t)+y*sin(t),y*cos(t)-x*sin(t)
        f = active(s+b*c,s-u*c+e*d,k,r)
        g = active(s+b*c,s-u*c-e*d,k,r)
        width = high-low
        # Integrate the linear payoff exactly over the arc.
        integ = 2*sin(width/2)
        ans += .5*((f+g)@(s*width-u*c*integ))
        if e>0:
            ans -= .5*(f-g)@d*integ/(n*e)
    return ans/(2*pi)-adj

def unbiased(panel,q,L,k,r,frames=None,seed=None):
    """Disjoint blocks by default or independent Haar frames if frames supplied."""
    panel = np.asarray(panel,float)
    T,N = panel.shape
    if T<3:
        raise ValueError("need two residual rows")
    s = panel.mean(0)
    # Helmert contrasts without storing a T by T matrix.
    j = np.arange(1,T)[:,None]
    z = (np.cumsum(panel[:-1],axis=0)-j*panel[1:])/np.sqrt(j*(j+1))
    if frames is None:
        pairs = ((z[i],z[i+1]) for i in range(0,T-2,2))
    else:
        if frames<1:
            raise ValueError("frames must be positive")
        rng = np.random.default_rng(seed)
        def frame():
            a = rng.normal(size=(2,T-1))
            a[0] /= np.linalg.norm(a[0])
            a[1] -= (a[1]@a[0])*a[0]
            a[1] /= np.linalg.norm(a[1])
            return a@z
        pairs = (frame() for _ in range(frames))
    return float(np.mean([circle(s,x,y,T,q,L,k,r) for x,y in pairs]))

def plugin(panel,q,L,k,r,cov=None,band=None,draws=None,seed=None):
    """Randomized integration of the plug-in. For unknown covariance supply (lo,hi).
    Default draw count sufficient for rate on the full spectral band.
    With the known matrix and q small, raise draws to at least T/q.
    """
    panel = np.asarray(panel,float)
    T,N = panel.shape
    if not 0<q<=T or not 1<=L<T or not 1<=r<k<N:
        raise ValueError("invalid design")
    s = panel.mean(0)
    if cov is None:
        if band is None or not 0<band[0]<band[1]:
            raise ValueError("supply covariance or spectral band")
        vals,vec = np.linalg.eigh(np.cov(panel.T))
        cov = (vec*np.clip(vals,*band))@vec.T
    if draws is None:
        draws = int(np.ceil(T*(1+1/q)))
    rng = np.random.default_rng(seed)
    z = rng.normal(size=(2,draws,N))@np.linalg.cholesky(cov).T
    return np.mean([active(a,b,k,r)@s for a,b in zip(s+z[0]/sqrt(q),s+z[1]/sqrt(L))])

def known(s,cov,T,q,L,k,r,draws=None,seed=None):
    """Finite unbiased MC approximation of the known-covariance UMVU via the
    same conditional integrals. Use an independent seed for each replication."""
    rng = np.random.default_rng(seed)
    if draws is None:
        draws = int(np.ceil(T*(1+1/q)))
    z = rng.normal(size=(draws,2,len(s)))@np.linalg.cholesky(cov).T
    return np.mean([circle(np.asarray(s),x,y,T,q,L,k,r) for x,y in z])

