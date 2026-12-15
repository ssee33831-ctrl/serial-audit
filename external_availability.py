"""Trace pre-existing RNA availability independently of additional follow-up filters.

Run alongside external_analysis.py. Public outputs are aggregate summaries only.
"""
import csv
import gzip
import hashlib
from itertools import islice
import sys
import urllib.request
import warnings

import numpy as np
import pandas as pd

from external_inputs import SOURCES, REFERENCE, FEATURES, initialize, metadata, verify
from external_analysis import B, options, weights, signed, intervals, difference

PARK='https://pmc-oa-opendata.s3.amazonaws.com/PMC7710739.1/41467_2020_19933_MOESM3_ESM.xlsx'
SHA='c384fb98d77f49d3588bdeb1c42970c81fcd7a967b7a61761c23350ad47d9f06'
SEED=20261218

def read_park(raw,out):
    file=raw/'Park_SupplementaryData1.xlsx'
    if not file.is_file() and '--fetch' in sys.argv:
        with urllib.request.urlopen(PARK,timeout=90) as resp:
            buf=resp.read()
        verify(hashlib.sha256(buf).hexdigest()==SHA,'Park supplementary table changed')
        with file.open('xb') as fh:fh.write(buf)
    verify(file.is_file() and hashlib.sha256(file.read_bytes()).hexdigest()==SHA,'Check Park Supplementary Data 1')
    pd.DataFrame([['10.1038/s41467-020-19933-0',PARK,SHA]],columns=['doi','public_url','sha256']).to_csv(
        out/'external_supp_source.tsv',sep='\t',index=False)
    with warnings.catch_warnings():
        # Ignore unsupported formatting extensions. The source workbook is never saved.
        warnings.filterwarnings('ignore',message='Unknown extension is not supported.*',category=UserWarning)
        s=pd.read_excel(file,sheet_name='S1',engine='openpyxl',usecols=[
           'sample_id','patient_id','time_point','subtype','WTS_data_available','tumor_purity','NAC_response'])
    verify(len(s)==281 and s.patient_id.nunique()==146 and not s.duplicated(['patient_id','time_point']).any(),'Clinical table key')
    verify(s.groupby('patient_id').NAC_response.nunique().eq(1).all(),'Park outcome mismatch')
    m=metadata(raw/'GSE123845_series_matrix.txt.gz')
    verify(set(s.loc[s.WTS_data_available=='Yes','sample_id'])==set(m.title),'WTS universe')
    j=s.merge(m,left_on='sample_id',right_on='title',validate='1:1')
    verify(len(j)==227 and j.time_point.eq(j.time).all() and j.patient_id.eq(j.title.str.rsplit('_',n=1).str[0]).all(),
           'Park subject or visit mismatch')
    verify(j.NAC_response.eq(j.pcr_status.map({'0':'pCR','1':'RD'})).all(),'Park pCR encoding mismatch')
    verify(np.allclose(j.tumor_purity,j.tumor_purity_consensus.astype(float),atol=1e-8),'Park consensus mismatch')
    return s,m

def availability(raw,out,breast):
    s,m=read_park(raw,out)
    a=m[m.time=='T1'].copy()
    a['person']=a.title.str.rsplit('_',n=1).str[0]
    follow=s.loc[s.time_point.eq('T2')].set_index('patient_id')
    a['wts']=a.person.map(follow.WTS_data_available).fillna('absent')
    paired=a.wts.eq('Yes').to_numpy()
    y=a.pcr_status.eq('0').to_numpy()
    X=np.log2(pd.read_csv(raw/'GSE123845_exp_tpm_matrix.csv.gz',index_col=0)[a.title].T+1)
    np.testing.assert_allclose(X.iloc[paired].to_numpy(),breast.t1.to_numpy(),atol=1e-12)
    verify(np.array_equal(y[paired],breast.high),'Park outcome alignment')
    subtype=a[paired].person.map(follow.subtype).to_numpy()
    keep=paired.copy()
    keep[paired]=dict(options(breast))['low20']
    verify((keep<=paired).all() and keep.sum()==54,'Nested breast sets')
    idx=np.ones(len(y),dtype=bool)
    rows=[]
    for label,start,end in [('T2 RNA availability',idx,paired),('Additional rank filter',paired,keep),('Combined',idx,keep)]:
        n,m=int((y&start).sum()),int((~y&start).sum())
        x,z=int((y&start&~end).sum()),int((~y&start&~end).sum())
        rd,l,h=difference(x,n,z,m)
        rows.append(dict(stage=label,pcr_total=n,pcr_lost=x,rd_total=m,rd_lost=z,
                         pcr_remaining=n-x,rd_remaining=m-z,difference_pp=100*rd,lo95_pp=100*l,hi95_pp=100*h))
    pd.DataFrame(rows).to_csv(out/'external_availability.tsv',index=False,sep='\t',float_format='%.10g')
    detail=[]
    for lab,mask in [('pCR',y),('RD',~y)]:
        detail.append(dict(response=lab,baseline_RNA=int(mask.sum()),no_T2_record=int((mask&a.wts.eq('absent')).sum()),
            T2_record_without_RNA=int((mask&a.wts.eq('No')).sum()),paired=int((mask&paired).sum()),
            removed_at_low20=int((mask&paired&~keep).sum()),retained=int((mask&keep).sum())))
    pd.DataFrame(detail).to_csv(out/'external_missingness.tsv',index=False,sep='\t')
    # Recompute baseline-only contrasts from the full baseline set, with one common draw
    # for the full set and nested subsets. The paired-only bootstrap has a different base.
    w=weights(y,SEED)
    cols=[*FEATURES,'Epithelial reference']
    values=np.stack([X[v].mean(axis=1) for v in [*FEATURES.values(),REFERENCE]],axis=1)
    rows=[]
    prev={}
    for key,mask in [('all_baseline',idx),('paired',paired),('retained',keep)]:
        signed_w,u,v=signed(w,y,mask)
        T=signed_w@values
        metrics={key:T}
        for name,previous in prev.items():
            metrics[key+'_minus_'+name]=T-previous
        prev[key]=T
        for metric,M in metrics.items():
            ci=intervals(M,u)
            ci2=intervals(M,v)
            for j,label in enumerate(cols):
                rows.append(dict(quantity=metric,feature=label,estimate=M[0,j],lo95=ci[j,0],hi95=ci[j,1],
                    usable=int(u[1:].sum()),distinct_lo95=ci2[j,0],distinct_hi95=ci2[j,1],
                    distinct_usable=int(v[1:].sum()),seed=SEED))
    pd.DataFrame(rows).to_csv(out/'external_baseline.tsv',index=False,sep='\t',float_format='%.10g')
    return subtype

def hnscc_extra(raw,out,c):
    m=metadata(raw/'GSE281729_series_matrix.txt.gz')
    with gzip.open(raw/list(SOURCES)[-1],'rt',encoding='utf-8') as f:
        read={r[1].strip():[v.strip() for v in r[2:]] for r in islice(csv.reader(f,delimiter='\t'),1,14)
              if r[1].strip() in ('Time Point','Doses','HPV','%Primary Response','% Overall Response')}
    d=pd.DataFrame(read)
    d['pid']=m.title.str.split('_').str[2].astype(int)
    d['geo']=m.title.str.contains('Surgery')
    d=d[~m.title.str.contains('Not a matched pair',regex=False)]
    verify(d.groupby('pid').HPV.nunique().eq(1).all() and d.HPV.isin(['Positive','Negative']).all(),'HPV coding')
    bad=d.loc[d.geo!=d['Time Point'].eq('Post'),'pid'].unique()
    a=d[d.geo&~d.pid.isin(bad)].sort_values('pid')
    verify(len(bad)==1 and len(a)==len(c.high) and np.array_equal(a['Doses'].astype(float),c.doses) and
           np.array_equal(a['%Primary Response'].str.rstrip('%').astype(float)>=20,c.high),'HNSCC ordering')
    invalid=(d.loc[d.geo,'% Overall Response'].str.rstrip('%').astype(float)>100).sum()
    pd.DataFrame([dict(deposited_columns=len(m),singletons=len(m)-len(d),pairs=len(d)//2,
                       time_discordant_pairs=len(bad),included_pairs=len(a),
                       overall_percent_above_100_in_30_pairs=invalid)]).to_csv(
                       out/'external_hnscc_qc.tsv',sep='\t',index=False)
    return a.HPV.to_numpy()

def main():
    root,out,cs=initialize()
    breast,neck=cs[:2]
    subtype=availability(root/'raw',out,breast)
    hpv=hnscc_extra(root/'raw',out,neck)
    group=np.array([a+' / '+str(int(t))+' dose(s)' for a,t in zip(hpv,neck.doses)])
    rows=[]
    for c,key,levels in [(breast,'Subtype',subtype),(neck,'HPV',hpv),(neck,'HPV and nivolumab doses',group)]:
        for rule,keep in options(c):
            if rule not in ('low10','low20','low30'):continue
            for level in np.unique(levels):
                g=levels==level
                rows.append(dict(cancer=c.cancer,filter_rule=rule,group=key,level=level,
                    higher_n=int((g&c.high).sum()),lower_n=int((g&~c.high).sum()),
                    removed_higher=int((g&c.high&~keep).sum()),removed_lower=int((g&~c.high&~keep).sum()),
                    retained_higher=int((g&c.high&keep).sum()),retained_lower=int((g&~c.high&keep).sum())))
    df=pd.DataFrame(rows)
    df.to_csv(out/'external_strata.tsv',sep='\t',index=False)
    print(df.query('filter_rule=="low20"').to_string(index=False))
    print('All 227 public breast RNA annotations matched Supplementary Data 1.')

if __name__=='__main__':main()
