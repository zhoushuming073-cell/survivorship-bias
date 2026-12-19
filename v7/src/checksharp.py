"""Independent checks for N=4, K=2, r=1, identity covariance.
Run from v7 with OPENBLAS_NUM_THREADS=1 python -B src/checksharp.py.
"""
import csv
from itertools import combinations,product
import numpy as np
from scipy.special import ndtr,roots_hermitenorm
from scipy.integrate import quad
from scipy.linalg import helmert

def phi(x):
    return np.exp(-x*x/2)/np.sqrt(2*np.pi)

def frozen(T,m,double):
    # Infinite separation. The selected pair is always 12, all cross-block
    # absolute differences have fixed signs. Tied pair contributions are independent.
    k = np.sqrt(m/(T-m))
    def h(x):
        return np.sqrt(2/T)*(x*(ndtr(x/k)-.5)-phi(x/k)/k)
    def moment(d):
        return 2*quad(lambda x:phi(x)*h(x)**d,0,14,points=[k,4*k],epsabs=1e-13)[0]
    assert abs(moment(1))<1.e-12
    L=T-m
    variance=(np.arcsin(L/T)+L/np.sqrt(m*(T+L)))/(np.pi*T)
    assert abs(variance-moment(2))<1e-12
    return (25+int(double))*moment(2)/36 + 1/((9 if double else 8)*T)

def gh(order):
    z,w = roots_hermitenorm(order)
    return z,w/np.sqrt(2*np.pi)

def flat(T,m,q,order,outer_order):
    # Integrate over 3 independent orthonormal contrasts of S. Conditional on
    # these, integrate over the maximum competing score outside each candidate pair.
    z,w = gh(order)
    p = np.array(list(product(range(order),repeat=3)))
    S = (z[p]@helmert(4))/np.sqrt(T)
    weights = w[p].prod(1)
    y,g = gh(outer_order)
    a = S*np.sqrt(q)
    payoff = np.zeros(len(S))
    total = np.zeros(len(S))
    cdfs = {(i,j):ndtr((a[:,i]-a[:,j])[:,None]-y)
            for i in range(4) for j in range(4) if i!=j}
    for i,j in combinations(range(4),2):
        k,l = sorted({0,1,2,3}-{i,j})
        pair = sum((cdfs[i,t]*cdfs[j,t]*(1-cdfs[u,t]))@g for t,u in ((k,l),(l,k)))
        gap = S[:,i]-S[:,j]
        total += pair
        payoff += (pair-1/6)*gap*(ndtr(gap*np.sqrt((T-m)/2))-.5)
    assert np.max(abs(total-1))<2e-8
    return weights@payoff**2

def save(path,rows):
    with open('results/'+path+'.csv','w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)

if __name__=='__main__':
    rows=[]
    for r in csv.DictReader(open('results/sharp.csv')):
        design=r['design']
        t,m,q = [int(r[k]) for k in ('T','m','q')]
        if design=='flat':
            method = 'plugin'
            a=flat(t,m,q,12,40)
            b=flat(t,m,q,20,56)
        else:
            method = 'umvu'
            a=b=frozen(t,m,design=='two_blocks')
        mc,se = float(r[method+'_mse']),float(r[method+'_se'])
        rows.append(dict(design=design,T=t,q=q,method=method,old_mse=mc,old_mcse=se,
                         check_mse=b,gh_abs_change=abs(b-a) if design=='flat' else None,
                         check_scaled=b*np.sqrt(t*m),old_z=(mc-b)/se))
    save('checksharp',rows)
