"""Exhaustive checks on small artificial inputs, without clinical data."""
from itertools import combinations
import unittest
import numpy as np
from rank_bounds import bounds

def brute(y,h,l,u,k,kh):
    vals=[]; counts=0;failed=0
    for drop in combinations(range(len(h)),k):
        keep = np.ones(len(h),bool)
        keep[list(drop)] = False
        if kh is not None and sum(keep&h) != kh:continue
        if (l[~keep,None] > u[None,keep]).any():continue
        counts+=1
        a,b=y[keep&~h],y[keep&h]
        if min(len(a),len(b))<2:failed+=1
        else:vals.append(a.mean(0)-b.mean(0))
    nan=np.full(y.shape[1],np.nan)
    return (np.min(vals,0) if vals else nan,np.max(vals,0) if vals else nan,counts,failed)

class Audit(unittest.TestCase):
    def test_against_joint_enumeration(self):
        rng=np.random.default_rng(561216)
        checks=0
        for n in (6,8,10):
            for i in range(12):
                h=rng.permutation(np.arange(n)<n//2)
                y=rng.normal(size=(n,9))
                l=rng.integers(0,5,size=n)
                u=l+rng.integers(0,4,size=n)
                for k in range(n+1):
                    for kh in [None,2,3]:
                        a,b,sets,bad=brute(y,h,l,u,k,kh)
                        lo,hi,r=bounds(y,h,l,u,k,kh)
                        self.assertEqual((sets,bad),(r['sets'],r['unsupported']))
                        np.testing.assert_allclose([lo,hi],[a,b],atol=1.e-11,rtol=0,equal_nan=True)
                        for rule in ['individual','counts']:
                            x,z,numbers=bounds(y,h,l,u,k,kh,rule)
                            self.assertGreaterEqual(numbers['sets'],sets)
                            if sets>bad:self.assertTrue((x<=a+1.e-11).all() and (z>=b-1.e-11).all())
                        checks+=1
        self.assertEqual(checks,972)
    def test_ties(self):
        h=np.repeat([0,1],4)
        l=np.ones(8)
        x=np.ones((8,3))
        for order in [np.arange(8),np.arange(7,-1,-1)]:
            a,b,r=bounds(x,h[order],l,l,3)
            self.assertEqual(r['sets'],56)
            self.assertEqual(r['unsupported'],8)
            self.assertEqual(r['valid'],48)
            np.testing.assert_allclose([a,b],0)
    def test_exclusions_and_no_support(self):
        h=np.repeat([0,1],4);y=np.arange(8.)[:,None];l=np.arange(8.)
        self.assertEqual(bounds(y,h,l,l,3)[2]['unsupported'],1)
        self.assertEqual(bounds(y,h,l,l,2,3)[2]['sets'],0)
        for lo,hi,k in [(l+1,l,2),(l,l,9),(l,l,-2),(l,l,1.2),(l,l*np.nan,2)]:
            with self.assertRaises(ValueError):bounds(y,h,lo,hi,k)
    def test_unsigned_count(self):
        h=np.repeat([0,1],4);y=np.arange(8.)[:,None];l=np.arange(8.)
        self.assertEqual(bounds(y,h,l,l,np.uint64(2),np.uint64(4))[2]['valid'],1)

    def test_partial_order(self):
        # A and B cannot occur in the wrong order even though each can cross the cutoff.
        h=np.array([0,0,1,1,0,0,1,1])
        l=np.array([0,3,0,0,10,10,10,10])
        u=np.array([1,4,5,5,10,10,10,10])
        y=np.arange(8.)[:,None]
        self.assertEqual(bounds(y,h,l,u,2)[2]['sets'],4)
        self.assertEqual(bounds(y,h,l,u,2,rule='individual')[2]['sets'],6)
if __name__=='__main__':
    unittest.main(verbosity=2)
