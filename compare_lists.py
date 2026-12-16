"""Compare a proposed score interval with a second ranking at a fixed deletion count."""
import argparse,sys
from pathlib import Path
import pandas as pd
import numpy as np
from overlap import count_shared,expand,radii,bounds
from matrix_audit import keyed

def compare(meta,t1,t2,exclude,width,out):
    m,x,y=map(keyed,(meta,t1,t2))
    if (not all(f.index.is_unique and set(f.index)==set(m.index) for f in (m,x,y)) or
        set(x)!=set(y) or not {'high','lower','upper','second'}<=set(m)):
        raise ValueError('Use unique matching IDs, identical feature names, and high/lower/upper/second fields.')
    X=x.loc[m.index].to_numpy(float);Y=y.loc[m.index,x.columns].to_numpy(float)
    h,l,u,t=m[['high','lower','upper','second']].to_numpy(float).T
    k=exclude
    if not all(np.isfinite(v).all() for v in [X,Y]) or not np.isin(h,[0,1]).all():
        raise ValueError('Need finite values at both visits and binary groups.')
    first,all_=radii(l,u,t,k)
    hits,total=count_shared(l,u,t,k,width)
    a,b,r=bounds(Y-X,h,*expand(l,u,width),k)
    c,d,z=bounds(Y-X,h,t,t,k)
    assert total==z['sets']
    summary=dict(n=len(h),excluded=k,width=width,first=first,all=all_,shared=hits,second=total,
        initial_lists=r['sets'],initial_unsupported=r['unsupported'],second_unsupported=z['unsupported'])
    frame=pd.DataFrame(dict(feature=x.columns,initial_min=a,initial_max=b,second_min=c,second_max=d))
    if z['valid'] and r['valid']:
        eps=1e-10
        frame['outside']=(c<a-eps)|(d>b+eps)
        frame['possible_opposite']=((a>eps)&(c< -eps))|((b< -eps)&(d>eps))
        frame['certain_opposite']=((a>eps)&(d< -eps))|((b< -eps)&(c>eps))
    else:
        for name in ('outside','possible_opposite','certain_opposite'):frame[name]=pd.NA
    out.mkdir(parents=True,exist_ok=True)
    for fn,o in [('lists',pd.DataFrame([summary])),('contrasts',frame)]:
        o.to_csv(out/(fn+'.tsv'),sep='\t',index=False,na_rep='NA',float_format='%.12g')
    print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for col in ('meta','t1','t2','out'):p.add_argument('--'+col,type=Path,required=True)
    p.add_argument('--exclude',type=int,required=True)
    p.add_argument('--width',type=float,default=0)
    compare(**vars(p.parse_args()))
