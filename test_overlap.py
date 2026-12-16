"""Brute-force verification of simultaneous feasibility, including interval and exact ties."""
from itertools import combinations
import numpy as np
from overlap import count_shared,radii,expand,bounds
from math import comb

def tests():
    rng=np.random.default_rng(571217)
    checked=0;endpoints=0;bad=0
    for n in [5,7,9,11]:
        for rep in range(10):
            s=rng.integers(0,11,n)/10
            u=np.minimum(1,s+rng.integers(0,4,n)/10)
            t=rng.integers(0,4,n)/3
            h=rng.permutation(np.arange(n)<(n//2))
            x=rng.normal(size=(n,4))
            for k in range(n+1):
                masks=np.ones((comb(n,k),n),bool)
                for j,z in enumerate(combinations(range(n),k)):masks[j,list(z)]=False
                def gap(a,b):
                    return np.max(np.where(masks,-np.inf,a),axis=1)-np.min(np.where(masks,b,np.inf),axis=1)
                wanted=gap(t,t)<=0
                dt=np.maximum(0,gap(s,u))/2
                np.testing.assert_allclose(radii(s,u,t,k),[dt[wanted].min(),dt[wanted].max()],atol=1e-12,rtol=0)
                for w in [0,.05,.1,.2]:
                    good=dt<=w+1e-12
                    assert count_shared(s,u,t,k,w)==((wanted&good).sum(),wanted.sum())
                    a,b=expand(s,u,w)
                    p,q,num=bounds(x,h,a,b,k)
                    valid=masks[good]
                    use=valid[(valid[:,h].sum(1)>=2)&(valid[:,~h].sum(1)>=2)]
                    assert num['sets']==len(valid) and num['valid']==len(use)
                    checked+=1
                    if not len(use):assert np.isnan([p,q]).all();bad+=1;continue
                    weights=np.where(h,-1/use[:,h].sum(1)[:,None],1/use[:,~h].sum(1)[:,None])*use
                    y=weights@x
                    np.testing.assert_allclose([p,q],[y.min(0),y.max(0)],rtol=0,atol=1e-11)
                    endpoints+=2*x.shape[1]
    for k in [-1,1.5,True,4]:
        try:radii([1,2],[1,2],[1,2],k)
        except ValueError:continue
        raise AssertionError('invalid count accepted')
    print('PASS',checked,'settings',bad,'unsupported',endpoints,'finite endpoints')
if __name__=='__main__':tests()
