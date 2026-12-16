"""Independent finite-list checks. Uses synthetic inputs only."""
import itertools as it
from math import comb
import numpy as np
from records import Audit
from budget import Budget

def require(v):
    if not v:
        raise AssertionError('verification mismatch')

def check(seed=912471,reps=115):
    rng=np.random.default_rng(seed)
    sets=checks=trials=0
    for t in range(reps):
        n=int(rng.integers(8,26))
        h=np.arange(n)%2
        s=rng.integers(0,1+t%4,n)
        f=np.zeros(n,bool)
        f[rng.choice(n-4,size=int(rng.integers(0,min(9,n-3))),replace=False)]=True
        d=(rng.integers(-4,5,(n,19))/4 if t%2 else rng.normal(size=(n,19)))
        if t%9==1:d[:]=0
        if t%7==1:d[:,:2]=h[:,None]*np.array([.25,.25-1e-10])
        a=Audit(d,h,f,s)
        obj=Budget(a,[0.,.25,.125,1.][t%4])
        ids=np.flatnonzero(f)
        for b in range(len(ids)+1):
            opt=-1
            for c in it.combinations(range(len(ids)),b):
                v=obj.direct(c)
                require(obj.score(c)==v)
                opt=max(opt,v)
                sets+=1
            for limit,alloc in [(2**a.k,128),(5,0),(0,3),(3,1000)]:
                r,w=obj.solve(b,limit,alloc,rounds=t%2,samples=t%4)
                require(r['lower']<=opt<=r['upper']<=obj.n)
                require(r['optimal']==(r['gap']==0))
                require(r['choices']==comb(a.k,b)==sum(r[k] for k in ('unresolved','enumerated','pruned')))
                require(len(set(w))==b and f[w].all())
                require(obj.direct(np.searchsorted(ids,w))==r['lower'])
                if limit==2**a.k:require(r['optimal'])
                checks+=1
        trials+=1
    for args in [(-1,), (a.k+1,), (True,), (.2,), (1,-1), (1,0,-1)]:
        try:obj.solve(*args)
        except ValueError:pass
        else:raise AssertionError(args)
    print('PASS',seed,'designs',trials,'subsets',sets,'solver checks',checks)
def wide():
    rng=np.random.default_rng(27403)
    # More than twelve exclusions. Include a split across two cells, ties
    # at the decision boundary, and the relaxed bound with enumeration off.
    h=np.arange(34)%2
    f=np.arange(34)<14
    for n in [1,3]:
        y=rng.normal(.1,.5,(len(f),41))
        y[:,:2]=h[:,None]*np.array([.25,.25-1e-10])
        obj=Budget(Audit(y,h,f,np.arange(len(f))//2%n))
        exact=max(obj.direct(c) for c in it.combinations(range(14),7))
        for lim in (0,1,128):
            for cap in (0,87,3432):
                r,ids=obj.solve(7,cap,lim,samples=5)
                require(r['lower']<=exact<=r['upper'])
                require(cap<3432 or (r['optimal'] and r['lower']==exact))
    print('PASS 2 larger problems, 6864 exhaustive subsets, 18 bounds')
if __name__=='__main__':
    check()
    wide()
