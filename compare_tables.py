"""Compare two complete NACI summary directories. Report every column, including keys."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd

def compare(old,new,out):
    columns = []
    for nm,k in dict(contrasts=5,crossed=6,epi4=6,g_coverage=5,grid=5,permutation=5,retention=1,shifts=5,table2=5,transfers=5).items():
        a,b=[pd.read_csv(d/(nm+'.tsv'),sep='\t') for d in (old,new)]
        assert list(a)==list(b) and a.shape==b.shape
        keys=list(a)[:k]
        a,b=[x.sort_values(keys).reset_index(drop=True) for x in (a,b)]
        assert a[keys].equals(b[keys]) and not a.duplicated(keys).any(),nm
        for name in a:
            x,y=a[name],b[name]
            assert x.isna().equals(y.isna()),(nm,name,'NA mask')
            idx=x.notna()
            x,y=x[idx],y[idx]
            num=x.dtype.kind in "fiu"
            tol=1e-8 if num and x.dtype.kind=='f' and name not in keys else 0.
            err=abs(x-y) if num else (x!=y).astype(float)
            se=err/np.maximum(1,abs(x)) if num else err
            columns.append([nm,name,len(idx),sum(~idx),int(sum(err==0)),max(err,default=0.),max(se,default=0.),tol,int(sum(se>tol))])
    r=pd.DataFrame(columns,columns="table field rows NA_both equal_nonmissing max_abs max_scaled tolerance failed".split())
    r.to_csv(out,sep='\t',index=False)
    print(r.groupby('table')[['max_abs','max_scaled','failed']].max())
    if r.failed.sum():
        print(r[r.failed>0]);raise ValueError("Non-equivalent results")
if __name__=='__main__':
    compare(*map(Path,sys.argv[1:]))
