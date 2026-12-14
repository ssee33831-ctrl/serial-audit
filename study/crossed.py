"""Post hoc crossing of the measured expression scale with follow-up retention.
Usage: python crossed.py ANALYSIS_ROOT NEW_OUTPUT.tsv after NACI fit.
"""
import numpy as np
import pandas as pd
from pathlib import Path
import sys
from paired import read, rng_draws, epi
def calculate(path):
    p=path/'InstaPrism_Expression'
    md=read(p/'scores.tsv')
    assert len(md)==42 and list(md.time)==['T1']*21+['T2']*21
    assert md['case'].nunique()==21 and md[['case','non_pCR']][:21].equals(md[['case','non_pCR']][21:].reset_index(drop=True))
    y=read(p/'inputs/naci.tsv.gz',index_col=0)
    assert y.index.is_unique and np.array_equal(y.columns,md.id)
    z=np.log2(1+y.loc[['CEACAM6']+epi]).to_numpy().reshape(10,2,21)
    assert np.isfinite(z).all()
    delta=z[:,1]-z[:,0]
    x=delta[0];e=delta[1:].mean(0)
    i,j=[np.flatnonzero(md.non_pCR.to_numpy()[:21]==k) for k in (1,0)]
    assert (len(i),len(j))==(16,5)
    I,J=rng_draws(i,j)
    res=[]
    for model in ['project','IP_default']:
        keep=md[model].to_numpy()[21:]>=0.10
        valid=(keep[I].sum(1)>=2)&(keep[J].sum(1)>=2)
        def make(a,b):
            def C(v,sel):
                def avg(m):
                    return (v[m]*sel[m]).sum(-1)/sel[m].sum(-1)
                return avg(a)-avg(b)
            out={}
            for key,k in [('all',np.ones(21,bool)),('retained',keep)]:
                out[key+'_tissue']=C(x,k);out[key+'_relative']=C(x-e,k)
                out[key+'_scale']=out[key+'_relative']-out[key+'_tissue']
                assert np.allclose(out[key+'_scale'],-C(e,k))
            for k in ['tissue','relative','scale']:
                out['selection_'+k]=out['retained_'+k]-out['all_'+k]
            assert np.allclose(out['selection_scale'],out['selection_relative']-out['selection_tissue'])
            return out
        point=make(i,j);boot=make(I[valid],J[valid])
        for name,val in point.items():
            res.append([model,0.10,'CEACAM6',name,val,*np.quantile(boot[name],[.025,.975]),sum(keep[i]),sum(keep[j]),valid.sum(),len(I)])
    return pd.DataFrame(res,columns='score cutoff marker term contrast conditional_low conditional_high kept_non kept_pCR usable draws'.split())
if __name__=='__main__':
    result=calculate(Path(sys.argv[1]))
    result.to_csv(sys.argv[2],sep='\t',index=False,mode='x',float_format='%.12g')
    print(result.round(4).to_string(index=False))
