"""Independent trigonometric and exhaustive-pool checks. Run python -B src/haar_check.py."""
import numpy as np
from itertools import combinations
from haar import DESIGNS, calc, reference

def brute(S,X,Y,k,r,T,L):
    n = len(S)
    pools = list(combinations(range(n),k))
    b = (L/(T*(T-L)))**.5
    c = ((T-L)/(T*L))**.5
    def outer(v,z):
        return float(set(v)==set(np.argsort(S+b*z)[-k:]))-1/len(pools)
    base = 0.
    correction = 0.
    for v in pools:
        u = (S-c*X)[list(v)]
        base += outer(v,X)*(np.sort(u)[-r:].mean()-u.mean())
        for i,j in combinations(v,2):
            x = (S[i]-S[j])/c
            gamma = X[i]-X[j]
            zeta = Y[i]-Y[j]
            radius = np.hypot(gamma,zeta)
            if abs(x) >= radius:
                continue
            for sign in (-1,1):
                t = np.arctan2(zeta,gamma)+sign*np.arccos(x/radius)
                rotated = np.cos(t)*X+np.sin(t)*Y
                u = S-c*rotated
                assert abs(u[i]-u[j])<1e-13
                if sum(u[m] > u[i] for m in set(v)-{i,j}) == r-1:
                    derivative = abs(-gamma*np.sin(t)+zeta*np.cos(t))
                    correction += derivative*outer(v,rotated)/(2*np.pi*c*r*L)
    return 1e4*np.array([base-correction,base])

if __name__ == '__main__':
    gen = np.random.default_rng(542377)
    for label,(mu,sd),k,r,T,L,rho,theta,_ in DESIGNS:
        n = len(mu)
        if label=='C0':
            assert abs(reference(mu,sd,T-L,L)-theta)<1e-10
        cov = np.outer(sd,sd)*rho**np.abs(np.subtract.outer(np.arange(n),np.arange(n)))
        mineig = np.linalg.eigvalsh(cov).min()
        assert mineig>0
        S,X,Y = gen.standard_normal((3,200,n))@np.linalg.cholesky(cov).T
        S = S/np.sqrt(T)+mu
        a = calc(S,X,Y,k,r,T,L)
        b = np.array([brute(s,x,y,k,r,T,L) for s,x,y in zip(S,X,Y)])
        err = abs(a-b).max()
        assert err<1e-8
        print(f'{label}: min_eigenvalue={mineig:.10g}, 200 draws, max_abs_error_bp={err:.6g}')
