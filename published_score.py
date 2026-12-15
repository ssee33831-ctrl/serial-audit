"""Post hoc paired assessment of the published MP6/7 score, using Fan et al. Table S11.
Run after mapping/fan_inputs.py with --atlas. No patient-level outputs are written.
Usage: python published_score.py WORKBOOK PRIVATE/inputs/naci_meta.tsv OUT.tsv
"""
from pathlib import Path
from hashlib import sha256
import sys
import pandas as pd
import numpy as np
from scipy.stats import t
def run(book,meta,out):
    assert sha256(Path(book).read_bytes()).hexdigest()=='f7825423588874f9ad9bdfcc96751915f5cdf09d122ca6b498b3013e72769f22'
    s=pd.read_excel(book,sheet_name='Table S11',header=2)
    assert len(s)==s.Patient.nunique()==21
    # Use the deterministic key assigned in workbook order by the accompanying mapping script.
    s['case']=['P%02d'%i for i in range(1,22)]
    m=pd.read_table(meta)
    assert len(m)==42 and m.id.eq(m.case+'_'+m.time).all()
    for v in ['T1','T2']:
        q=s.merge(m.loc[m.time==v],on='case',validate='1:1',how='left')
        assert q.non_pCR.eq(q.Response.eq('non-pCR').astype(int)).all() and q.project.notna().all()
    x=q['MP6/7 score (pre)'].to_numpy()
    y=q['MP6/7 score (post)'].to_numpy()
    vals=np.c_[x,y,y-x]
    assert np.isfinite(vals).all()
    def group(mask):
        idx=np.where(mask)[0]
        return idx
    low,high=group(q.non_pCR.eq(1)),group(q.non_pCR.eq(0))
    assert (len(low),len(high))==(16,5)
    rng=np.random.default_rng(20261213)
    samples=[rng.choice(ix,(10000,len(ix))) for ix in [low,high]]
    rows=[]
    for threshold in [0,.1,.15,.2,.25,.3]:
        use=(q.project.to_numpy()>=threshold)
        lv=vals[low[use[low]]];hv=vals[high[use[high]]]
        if min(len(lv),len(hv))<2:
            rows.append(dict(minimum=threshold,n_non=len(lv),n_pCR=len(hv),comparison='suppressed'))
            continue
        estimate=lv.mean(0)-hv.mean(0)
        a,b=lv.var(0,ddof=1)/len(lv),hv.var(0,ddof=1)/len(hv)
        half=t.ppf(.975,(a+b)**2/(a*a/(len(lv)-1)+b*b/(len(hv)-1)))*np.sqrt(a+b)
        def selected(ix):
            mask=use[ix]
            n=mask.sum(1)
            unique=(np.diff(np.sort(np.where(mask,ix,-1),axis=1),axis=1)!=0).sum(1)+mask.all(1).astype(int)
            val=(vals[ix]*mask[:,:,None]).sum(1)/np.maximum(1,n[:,None])
            return val,n,unique
        l,r=map(selected,samples)
        bs=l[0]-r[0]
        if threshold==0:full=estimate.copy();original=bs.copy()
        ok=(l[1]>=2)&(r[1]>=2);strict=(l[2]>=2)&(r[2]>=2)
        ci=np.quantile((bs-original)[ok],[.025,.975],axis=0)
        dis=np.quantile((bs-original)[strict],[.025,.975],axis=0)
        for j,label in enumerate(['T1','T2','Change']):
            rows.append(dict(minimum=threshold,n_non=len(lv),n_pCR=len(hv),comparison=label,
                mean_non=lv.mean(0)[j],mean_pCR=hv.mean(0)[j],contrast=estimate[j],
                welch_low=estimate[j]-half[j],welch_high=estimate[j]+half[j],selection=estimate[j]-full[j],
                low=ci[0,j],high=ci[1,j],usable=ok.sum(),distinct_low=dis[0,j],distinct_high=dis[1,j],distinct_usable=strict.sum()))
        assert abs(estimate[2]-estimate[1]+estimate[0])<1e-10
    tab=pd.DataFrame(rows)
    assert list(tab.query("minimum==0.10 and comparison=='Change'").iloc[0][['n_non','n_pCR']])==[14,3]
    tab.to_csv(out,sep='\t',index=False,float_format='%.12g',lineterminator='\n')
    print(tab.round(5).to_string(index=False))
if __name__=='__main__': run(*sys.argv[1:])
