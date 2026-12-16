"""Exact compatibility between two interval rankings, including boundary ties.
No application-specific thresholds are built into the algorithms.
"""
import sys,math
from pathlib import Path
import numpy as np
from rank_bounds import blocks,bounds

def inputs(lo,hi,target,k):
    lo,hi,target=[np.asarray(x,float) for x in (lo,hi,target)]
    if not (lo.ndim==1 and len(lo)>0 and lo.shape==hi.shape==target.shape and
            np.isfinite([lo,hi,target]).all() and (lo<=hi).all() and
            isinstance(k,(int,np.integer)) and not isinstance(k,(bool,np.bool_)) and 0<=k<=len(lo)):
        raise ValueError('Require aligned finite score vectors, ordered limits and an integer deletion count')
    return lo,hi,target,int(k)

def expand(lo,hi,radius):
    """Encode the expanded order via ranks, allowing equality within 1e-12 score units."""
    if not np.isfinite(radius) or radius<0:raise ValueError('Negative or nonfinite radius')
    sort=np.sort(lo)
    return np.searchsorted(sort,lo),((sort[None,:]-hi[:,None])<=2*radius+1.e-12).sum(1)-1

def count_shared(lo,hi,target,k,radius=0.):
    """Return (compatible lists, all target lists). Lists are distinct patient sets."""
    lo,hi,t,k=inputs(lo,hi,target,k)
    n=len(lo)
    l,u=expand(lo,hi,radius)
    if k==0:return 1,1
    edge=np.partition(t,k-1)[k-1]
    forced_in=t>edge
    forced_out=t<edge
    total=math.comb(int((t==edge).sum()),k-int(forced_out.sum()))
    num=0
    for keep,free in blocks(l,u,k):
        if np.any((keep&forced_out)|(forced_in&~(keep|free))):continue
        flexible=free&~(forced_in|forced_out)
        take=n-k-int((keep|forced_in).sum())
        if 0<=take<=flexible.sum():num+=math.comb(int(flexible.sum()),take)
    assert 0<=num<=total
    return num,total

def radii(lo,hi,target,k):
    """First equal half-width admitting at least one, then every target set."""
    lo,hi,t,k=inputs(lo,hi,target,k)
    if k in (0,len(lo)):return 0.,0.
    r=np.unique(np.maximum(0,lo[:,None]-hi[None,:])/2)
    def first(whole):
        i,j=0,len(r)-1
        while i<j:
            h=(i+j)//2
            a,b=count_shared(lo,hi,t,k,r[h])
            if a>=(b if whole else 1):j=h
            else:i=h+1
        return float(r[i])
    return first(False),first(True)
