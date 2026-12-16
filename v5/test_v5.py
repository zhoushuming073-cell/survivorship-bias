"""Small, deterministic regression checks; no data downloads."""
import unittest
from itertools import combinations
import numpy as np
from numpy.testing import assert_allclose,assert_array_equal
from scipy.stats import norm

import simulate as m
from empirical import signals,active,circular_counts,screen
from review.oracle import oracle


class TestCore(unittest.TestCase):
    def test_pairs_and_ties(self):
        rng = np.random.default_rng(932)
        r = rng.integers(-4,5,(40,9,3))
        v = m.augmented(r).mean(1)
        actual = m.contrast(v[:,3:],m.select(v[:,:3]))
        expected = []
        for x in r:
            pool = tuple(sorted(screen(x.sum(0),2)))
            vals = {}
            for i,j in combinations(range(3),2):
                g = []
                for a,b in zip(x,x[1:]):
                    move = b[i]-b[j]
                    g.append(0 if a[i]==a[j] else (.5*move if a[i]>a[j] else -.5*move))
                vals[i,j]=np.mean(g)
            expected.append(vals[pool]-np.mean(list(vals.values())))
        assert_allclose(actual,expected,atol=1e-14)

    def test_no_lookahead_given_pool(self):
        r = np.arange(100).reshape(20,5)
        for lag in (1,3):
            before = signals(r,lag)
            changed = r.copy()
            changed[10:] *= -1
            after = signals(changed,lag)
            assert_array_equal(before[:11-lag],after[:11-lag])
            self.assertTrue((before[11-lag]!=after[11-lag]).any())

    def test_active_tie_and_translation(self):
        s = np.array([[4,4,1],[0,0,0]])
        y = np.array([[1.,3.,7.],[1.,0.,3.]])
        idx = np.array([[0,1,2]])
        a = active(s,y,idx)
        assert_allclose(a,[[2-11/3,0]],atol=1e-14)
        assert_allclose(a,active(s+140,y+100,idx),atol=1e-13)

    def test_circular_seams(self):
        x = np.arange(2*55*6).reshape(2,55,6)
        for n in (8,27,55):
            l = round(n**(1/3))
            starts = np.random.default_rng(33).integers(55,size=(2,21,-(-n//l)),dtype=np.int32)
            dates = ((starts[:,:,:,None]+np.arange(l))%55).reshape(2,21,-1)[:,:,:n]
            manual = x[np.arange(2)[:,None,None],dates].mean(axis=2)
            assert_allclose(m.draws(x,n,21,np.random.default_rng(33)),manual,atol=1e-12)
            count = circular_counts(55,l,100,np.random.default_rng(71))
            assert_array_equal(count.sum(1),np.full(100,55))

    def test_rb_by_deterministic_integration(self):
        z,w = np.polynomial.hermite.hermgauss(72)
        mu,sig,_ = m.params('base',120,'1')
        v = np.hypot(sig[m.I],sig[m.J])
        delta = mu[m.I]-mu[m.J]
        target = delta*(norm.cdf(delta/v)-.5)
        for n in (2,7,120):
            # Each row is built for one pair marginal separately.
            for ix,(i,j) in enumerate(zip(m.I,m.J)):
                sample = np.zeros((len(z),3))
                sample[:,i]=delta[ix]+v[ix]*z*np.sqrt(2/n)
                est = w@m.cond(sample,sig,n)[:,ix]/np.sqrt(np.pi)
                self.assertAlmostEqual(est,target[ix],places=12)

    def test_projection_at_truth_and_corner(self):
        for key in list(m.cells())[::3]:
            mu,sig,rho = m.params(*key[:3])
            t = key[1]
            if rho:
                continue
            exact = oracle(t,mu,sig)['theta']
            inputs = np.stack([mu,mu+sig*norm.ppf(1-.05/6)/np.sqrt(t)*np.array([1,-1,1])])
            lo,hi,rem=m.projection(inputs,sig,t)
            self.assertTrue(((lo<=exact)&(exact<=hi)&(rem>=0)).all())

    def test_replication_order(self):
        a,b = ('base',120,'1',0),('ar',120,'0',0)
        d = m.experiment(a,13,15)
        m.experiment(b,13,15)
        for k,v in m.experiment(a,13,15).items():
            assert_array_equal(d[k],v)
        self.assertEqual(len(set(m.cells())),30)


if __name__=='__main__':
    unittest.main()
