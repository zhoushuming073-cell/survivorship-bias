"""Tests target and argument invariances. No external inputs or downloads."""
import unittest
import numpy as np
from numpy.testing import assert_allclose
from check import configuration, model_estimate, payoff, subsets, split_qmc


class Invariants(unittest.TestCase):
    def setUp(self):
        self.rng=np.random.default_rng(1747)

    def cases(self):
        for i in range(4):
            k,r,t,l,mu,cov=configuration(i)
            s,c,d=self.rng.standard_normal((3,64,len(mu)))@np.linalg.cholesky(cov).T
            s=s/np.sqrt(t)+mu
            for at in (True,False):
                yield s,c,d,k,r,t,l,l/(t-l)*(1 if at else 2),at

    def assert_model(self,a,b):
        for x,y in zip(a,b):
            if x is not None:
                assert_allclose(x,y,rtol=0,atol=3e-13)

    def test_common_noise_cancels_pathwise(self):
        for s,c,d,*rest in self.cases():
            got=model_estimate(s,c,d,*rest)
            shift=self.rng.normal(size=(3,len(s),1))
            self.assert_model(got,model_estimate(s+shift[0],c+shift[1],d+shift[2],*rest))

    def test_permutation_and_pointwise_scale(self):
        for s,c,d,*rest in self.cases():
            idx=self.rng.permutation(s.shape[1])
            got=model_estimate(s,c,d,*rest)
            self.assert_model(got,model_estimate(s[:,idx],c[:,idx],d[:,idx],*rest))
            enlarged=model_estimate(2*s,2*c,2*d,*rest)
            self.assert_model(got,[None if x is None else x/2 for x in enlarged])

    def test_degenerate_subsets_and_hold_all(self):
        s,c,d,k,r,t,l,lam,at=next(self.cases())
        z=model_estimate(s,c,d,s.shape[1],1,t,l,lam,at)
        assert_allclose(z[0],0,atol=0)
        z=model_estimate(s,c,d,k,k,t,l,lam,at)
        assert_allclose(z[0],0,atol=1e-15)

    def test_complementary_inner_payoff(self):
        v,w=self.rng.normal(size=(2,100,5))
        u=subsets(5,4)
        for r in (1,2,3):
            assert_allclose(r*payoff(v,w,u,r),-(4-r)*payoff(-v,w,u,4-r),atol=2e-15)

    def test_v5_anchor(self):
        q,se=split_qmc(0,'end',40,12,16)
        self.assertLess(abs(q-.0036455734602203324),3*se)


if __name__=='__main__':
    unittest.main()
