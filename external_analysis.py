"""Calculate aggregate external-cohort contrasts. Run with --root PATH [--fetch]."""
from collections import defaultdict
import hashlib
from math import floor,hypot,sqrt
import os
from statistics import NormalDist
import sys

import numpy as np
import pandas as pd
from external_inputs import REFERENCE, BASAL, FEATURES, initialize, verify, platform

B=10_000
SEED=20261215

def wilson(x,n):
    z=NormalDist().inv_cdf(.975)
    p=x/n
    a=p+z*z/(2*n)
    d=1+z*z/n
    h=z*sqrt((p*(1-p)+z*z/(4*n))/n)
    return (a-h)/d,(a+h)/d

def difference(x,n,y,m):
    a,b=x/n,y/m
    l1,u1=wilson(x,n)
    l2,u2=wilson(y,m)
    return a-b, a-b-hypot(a-l1,u2-b), a-b+hypot(u1-a,b-l2)

def options(c):
    # Same selection for both visits. Baseline expression does not determine eligibility.
    n=len(c.score)
    order=np.lexsort((c.tie,c.score))
    for q in [10,20,30]:
        k=floor(n*q/100+.5)
        lo,hi=order[k-1],order[k]
        verify((c.score[lo],c.tie[lo])<(c.score[hi],c.tie[hi]),'Unresolved rank tie')
        mask=np.ones(n,dtype=bool)
        mask[order[:k]]=False
        yield f'low{q}',mask
        if c.score[lo]==c.score[hi]:
            yield f'low{q}_retain_ties',c.score>=c.score[lo]
            yield f'low{q}_exclude_ties',c.score>c.score[lo]

def weights(high,seed):
    # Row 0 is the observed sample. Rows 1...B resample whole patient pairs by outcome.
    rng=np.random.default_rng(seed)
    w=np.ones((B+1,len(high)))
    for g in (high,~high):
        n=int(g.sum())
        w[1:,g]=rng.multinomial(n,np.full(n,1/n),size=B)
    return w

def signed(w,y,retained):
    lower=w*(retained&~y)
    higher=w*(retained&y)
    low_n,high_n=lower.sum(1),higher.sum(1)
    usable=(low_n>=2)&(high_n>=2)
    unique=(np.count_nonzero(lower,1)>=2)&(np.count_nonzero(higher,1)>=2)
    verify(np.all(usable>=unique) and usable[0] and unique[0],'Group support')
    return (lower/np.maximum(1,low_n[:,None])-higher/np.maximum(1,high_n[:,None])),usable,unique

def terms(A,R,V,ref):
    a=A@V
    r=R@V
    ar=a-(A@ref)[:,None]
    rr=r-(R@ref)[:,None]
    scale=ar-a
    selection=r-a
    interaction=(rr-ar)-selection
    total=rr-a
    np.testing.assert_allclose(total,scale+selection+interaction,atol=1e-11)
    np.testing.assert_allclose(interaction,-(R-A)@ref[:,None]*np.ones((1,V.shape[1])),atol=1e-11)
    return dict(tissue_all=a,tissue_retained=r,relative_all=ar,relative_retained=rr,
                scale=scale,selection=selection,relative_selection=rr-ar,
                interaction=interaction,total=total)

def intervals(values,valid):
    ok=valid.copy()
    ok[0]=False
    return np.quantile(values[ok],[.025,.975],axis=0).T

def common_genes(cohorts):
    # Include nonconstant genes observed on both platforms, outside reference and selection sets.
    shared=None
    for c in cohorts:
        if c.scenario!='primary':continue
        m=np.vstack((c.t1.to_numpy(),c.t2.to_numpy()))
        genes=set(c.t1.columns[(np.ptp(m,axis=0)>0)&((m>0).mean(axis=0)>=.2)])
        shared=genes if shared is None else genes&shared
    return sorted(shared-set(REFERENCE+BASAL))

def metrics(d,key,attr,vals):
    qu=np.quantile(vals,[.1,.25,.5,.75,.9])
    d['distribution'].append(dict(**key,quantity=attr,genes=len(vals),
        p10=qu[0],p25=qu[1],median=qu[2],p75=qu[3],p90=qu[4],
        median_absolute=np.median(abs(vals)),positive=int((vals>0).sum()),negative=int((vals<0).sum())))

def run(c,seed,shared,d):
    n=len(c.score)
    y=c.high
    w=weights(y,seed)
    A,full,full_unique=signed(w,y,np.ones(n,dtype=bool))
    pre,post=[np.stack([X[v].mean(axis=1) for v in FEATURES.values()],axis=1) for X in (c.t1,c.t2)]
    r1,r2=[X[REFERENCE].mean(axis=1).to_numpy() for X in (c.t1,c.t2)]
    gene_delta=(c.t2[shared]-c.t1[shared]).to_numpy()
    for rule,keep in options(c):
        R,ok,unq=signed(w,y,keep)
        k=dict(cancer=c.cancer,scenario=c.scenario,rule=rule)
        nh,nl=int(y.sum()),int((~y).sum())
        x,z=int((y&~keep).sum()),int((~y&~keep).sum())
        rd,l,h=difference(x,nh,z,nl)
        d['selection'].append(dict(**k,n=n,excluded=n-int(keep.sum()),higher_n=nh,higher_excluded=x,
            lower_n=nl,lower_excluded=z,difference_pp=rd*100,lower95_pp=l*100,upper95_pp=h*100,
            boot_attempts=B,boot_usable=int(ok[1:].sum()),boot_distinct=int(unq[1:].sum()),
            seed=seed))
        if c.doses is not None:
            for num in (1,2):
                g=(c.doses==num)
                d['dose'].append(dict(**k,doses=num,pairs=g.sum(),higher=(g&y).sum(),lower=(g&~y).sum(),
                    higher_removed=(g&y&~keep).sum(),lower_removed=(g&~y&~keep).sum(),
                    primary_complete=(g&c.complete).sum(),primary_complete_removed=(g&c.complete&~keep).sum()))
        # Full-only quantities use all evaluable draws. Subset contrasts and displacements
        # use the same resample for both the original and retained series.
        visits={}
        for visit,V,ref in [('baseline',pre,r1),('followup',post,r2),('change',post-pre,r2-r1)]:
            T=terms(A,R,V,ref)
            T['reference_all']=(A@ref)[:,None]
            T['reference_retained']=(R@ref)[:,None]
            visits[visit]=T
            for stat,M in T.items():
                allpairs=stat in ('reference_all','tissue_all','relative_all','scale')
                u=full if allpairs else ok
                v=full_unique if allpairs else unq
                valid=intervals(M,u)
                distinct=intervals(M,v)
                names=['Epithelial reference'] if stat.startswith('reference_') else list(FEATURES)
                if stat in ('scale','interaction'): names=['Common offset']
                for j,name in enumerate(names):
                    d['effects'].append(dict(**k,feature=name,visit=visit,quantity=stat,estimate=M[0,j],
                        lo95=valid[j,0],hi95=valid[j,1],usable=u[1:].sum(),
                        distinct_lo95=distinct[j,0],distinct_hi95=distinct[j,1],distinct_usable=v[1:].sum()))
        for stat,t in visits['change'].items():
            np.testing.assert_allclose(t,visits['followup'][stat]-visits['baseline'][stat],atol=1e-11)
        if c.scenario!='primary' or rule not in ('low10','low20','low30'):continue
        G=terms(A[:1],R[:1],gene_delta,r2-r1)
        for stat,m in G.items():
            metrics(d,k,stat,m[0])
        for first,last in [('tissue_all','tissue_retained'),('tissue_all','relative_all'),
                           ('relative_all','relative_retained'),('tissue_all','relative_retained')]:
            a,b=G[first][0],G[last][0]
            denom=(abs(a)>=.25)&(abs(b)>=.25)
            d['directions'].append(dict(**k,start=first,end=last,genes=len(a),opposite=int((a*b<0).sum()),
                both_abs_ge_025=denom.sum(),opposite_both_abs_ge_025=int(((a*b<0)&denom).sum())))
        if rule=='low20':
            for g,r in zip(shared,np.stack([G[k][0] for k in G],axis=1)):
                d['gene_changes'].append(dict(cancer=c.cancer,gene=g,**dict(zip(G,r))))
            for stat,i in [('tissue_all','A'),('tissue_retained','R')]:
                # Direct independent mean checks for a gene included in the symbol intersection.
                take=np.ones(n,dtype=bool) if i=='A' else keep
                verify(np.isclose(gene_delta[take&~y,shared.index('MKI67')].mean()-
                                  gene_delta[take&y,shared.index('MKI67')].mean(),
                                  visits['change'][stat][0,0]),'Focal contrast mismatch')

def main():
    root,out,cohorts=initialize()
    d=defaultdict(list)
    genes=common_genes(cohorts)
    for c,seed in zip(cohorts,[SEED,SEED+1,SEED+2,SEED+2],strict=True):
        run(c,seed,genes,d)
    for name,rows in d.items():
        df=pd.DataFrame(rows)
        df.to_csv(out/('external_'+name+'.tsv'),index=False,sep='\t',float_format='%.10g')
        if name=='selection':print(df.to_string(index=False))
    print(f'Shared variable gene symbols outside both marker sets: {len(genes)}')
    print(f'Python {platform.python_version()}, pandas {pd.__version__}, numpy {np.__version__}')
    print('All patient, visit, decomposition and focal contrast checks passed.')

if __name__=='__main__':
    main()
