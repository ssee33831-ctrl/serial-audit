"""Partial exclusion records for a paired mean contrast."""
from itertools import combinations
from math import comb, prod
import numpy as np
import pandas as pd

TOL=1e-10


def check_alignment(matrix, *vectors):
    """Reject duplicated labels and reordered pandas inputs before array conversion."""
    index = None
    if isinstance(matrix, pd.DataFrame):
        if not matrix.index.is_unique or not matrix.columns.is_unique:
            raise ValueError("Duplicate patient or feature.")
        index = matrix.index
    for series in vectors:
        if isinstance(series, pd.Series):
            if not series.index.is_unique or (index is not None and not series.index.equals(index)):
                raise ValueError("Align all series to the same unique patient index.")
            index = series.index


def checked_strata(values, n):
    """Preserve exact codes. Never split a cell by padding or missing labels."""
    if isinstance(values, (str, bytes)):
        raise ValueError("Supply one stratum code per pair.")
    labels = list(values)
    if len(labels) != n:
        raise ValueError("Supply one stratum code per pair.")
    if all(isinstance(v, str) for v in labels):
        missing = {"na", "n/a", "nan", "none", "null", "<na>", "nat"}
        if any(not v or v != v.strip() or v.casefold() in missing
               or any(ord(c) < 32 or c in "\u200b\ufeff" for c in v) for v in labels):
            raise ValueError("Stratum codes cannot be missing, padded or contain hidden separators.")
    elif not all(isinstance(v, (int, float, np.integer, np.floating))
                 and not isinstance(v, (bool, np.bool_)) and np.isfinite(v) for v in labels):
        raise ValueError("Use all text or all finite numeric stratum codes.")
    return labels


def binary(v):
    x=np.asarray(v)
    if x.ndim!=1 or not np.isin(x,[0,1]).all():raise ValueError("binary vector required")
    return x.astype(bool)

class Audit:
    """Rows are complete pairs. A True flag denotes a recorded exclusion."""
    def __init__(self,Y,high,failed,strata=None):
        check_alignment(Y, high, failed, strata)
        Y=np.asarray(Y,float)
        self.h=h=binary(high)
        self.f=f=binary(failed)
        if Y.ndim!=2 or not Y.shape[1] or not np.isfinite(Y).all() or len(h)!=len(Y) or f.shape!=h.shape:
            raise ValueError("need one finite row and two binary labels per pair")
        s = ['all']*len(h) if strata is None else checked_strata(strata, len(h))
        cells={}
        for i,(a,b) in enumerate(zip(h,s)):cells.setdefault((a,b),[]).append(i)
        self.cells=[np.array(i) for i in cells.values()]
        self.r=[int(f[i].sum()) for i in self.cells]
        n0,n1=(int(((h==a)&~f).sum()) for a in [0,1])
        if min(n0,n1)<2:raise ValueError("fewer than two retained in a group")
        self.w=Y*np.where(h,-1/n1,1/n0)[:,None]
        self.value=self.w[~f].sum(0)
        if not np.isfinite(self.value).all():raise ArithmeticError("Contrast overflow, rescale input")
        self.count=prod(comb(len(i),r) for i,r in zip(self.cells,self.r))
        self.k=sum(self.r)

    def floor(self,confirmed,sign):
        """Minimum signed contrast over every completion of these verified failures."""
        a=binary(confirmed)
        if a.shape!=self.f.shape or (a & ~self.f).any():raise ValueError("invalid verified subset")
        w=self.w*sign
        ans=w[~a].sum(0)
        for ix,r in zip(self.cells,self.r):
            t=r-int(a[ix].sum())
            if t:ans-=np.sort(w[ix[~a[ix]]],axis=0)[-t:].sum(0)
        if not np.isfinite(ans).all():raise ArithmeticError("Bound overflow, rescale input")
        return ans

    def bounds(self):
        z=np.zeros_like(self.f)
        return self.floor(z,1),-self.floor(z,-1)

    def frontier(self):
        """Optimal lower margins at each budget. A different subset per column."""
        w=self.w*np.sign(self.value)
        dp=w.sum(0,keepdims=True)
        for ix,r in zip(self.cells,self.r):
            if not r:continue
            failed=w[ix[self.f[ix]]]
            cols=np.arange(w.shape[1])
            order=failed.argsort(axis=0,kind='stable')
            gains=[]
            for j in range(r+1):
                known=failed[order[:j],cols].sum(0)
                v=np.vstack([failed[order[j:],cols],w[ix[~self.f[ix]]]])
                worst=np.sort(v,axis=0)[-(r-j):].sum(0) if j<r else 0.
                gains.append(-known-worst)
            nxt=np.full((len(dp)+r,w.shape[1]),-np.inf)
            for j,delta in enumerate(gains):
                np.maximum(nxt[j:j+len(dp)],dp+delta,out=nxt[j:j+len(dp)])
            dp=nxt
        return dp

    def target(self,threshold):
        if not np.isfinite(threshold) or threshold<0:raise ValueError("threshold must be nonnegative")
        return (np.abs(self.value)>TOL)&(np.abs(self.value)>=threshold-TOL)

    def minimum(self,threshold=.25):
        target=self.target(threshold)
        z=self.frontier()
        ok=(z>TOL)&(z>=threshold-TOL)
        if not (ok[-1]==target).all():raise ArithmeticError("numerical boundary. rescale input")
        return np.where(target,np.argmax(ok,axis=0),-1)

    def shared(self,threshold=.25,limit=4096):
        """Exact best common subset, worst and uniform average by subset size."""
        if 2**self.k>limit:raise ValueError("shared search exceeds limit. use per-feature minimum")
        target=self.target(threshold)
        for j in range(self.k+1):
            nums=[];winner=()
            for choice in combinations(np.flatnonzero(self.f),j):
                a=np.zeros_like(self.f)
                a[list(choice)]=True
                y=self.floor(a,np.sign(self.value))
                n=int((target&(y>TOL)&(y>=threshold-TOL)).sum())
                if not nums or n>best:best=n;winner=choice
                nums.append(n)
            yield dict(records=j,subsets=len(nums),best=best,worst=min(nums),
                       uniform_mean=sum(nums)/len(nums),number_best=nums.count(best)),winner

def main():
    import argparse
    from pathlib import Path
    import pandas as pd
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pairs",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--threshold",type=float,default=.25)
    p.add_argument("--shared",action="store_true")
    p.add_argument("--local-witness",action="store_true",help="also save sensitive row indices locally")
    a=p.parse_args()
    from .matrix import read_tsv
    x=read_tsv(a.pairs)
    if list(x.columns[:3])!=['high','failed','stratum']:p.error("first columns must be high failed stratum")
    for col in ('high', 'failed'):
        x[col] = pd.to_numeric(x[col], errors='raise')
    z=Audit(x.iloc[:,3:],x.high,x.failed,x.stratum)
    l,u=z.bounds()
    res=pd.DataFrame(dict(feature=x.columns[3:],contrast=z.value,lower=l,upper=u,
                          minimum_verified=z.minimum(a.threshold)))
    a.out.mkdir(exist_ok=False,parents=True)
    res.to_csv(a.out/'features.tsv',sep='\t',index=False)
    print(z.count,"feasible lists before verification")
    if a.shared:
        rows=[]
        for record,choice in z.shared(a.threshold):
            if a.local_witness:record['private_rows_1_based']=','.join(str(i+1) for i in choice)
            rows.append(record)
        pd.DataFrame(rows).to_csv(a.out/'shared.tsv',sep='\t',index=False)
if __name__=="__main__":main()
