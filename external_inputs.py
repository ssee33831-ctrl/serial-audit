"""Read public GEO matrices locally, check visit identity, and produce aggregate calibration values.

No patient-level data are written to the results directory. Raw input files must not
be bundled with this code. Source identifiers are used in memory only.
"""
import argparse
import csv
from dataclasses import dataclass
import gzip
import hashlib
from itertools import islice
from pathlib import Path
import platform
import urllib.request
import numpy as np
import pandas as pd

SOURCES = {
    "GSE123845_series_matrix.txt.gz": "f7279ba6ca474d22e880d134bea688101050fab4a7653cd33ec3367f975a9d53",
    "GSE123845_exp_tpm_matrix.csv.gz": "75a5d1b2236e90de539212945b6898fb9707637a3b0cec84b89c3358a3b0fdb7",
    "GSE281729_series_matrix.txt.gz": "ba94eabfc5011400e5f00d7a771fa8ef2a9d677f234613e5caf463bed5aeab2b",
    "GSE281729_Mastrolonardo_etal_expressions_logTPM_Nivo-IDO_Bulk-RNAseq_Processed_File.txt.gz":
    "f8d1a95019e6ea465f1315ff07d656ca58ab7e8c12aede870e9de9b5c972cab9",
}
REFERENCE = ["EPCAM", "KRT8", "KRT18", "KRT19"]
BASAL = ["KRT5", "KRT14", "TP63"]
FEATURES = {
    "MKI67": ["MKI67"], "IRF1": ["IRF1"],
    "Proliferation": ["MKI67","TOP2A","BIRC5","UBE2C","PCNA"],
    "T-cell / cytolytic": ["CD3D","CD3E","CD8A","GZMA","PRF1"]
}

def verify(ok, msg):
    if not ok:
        raise ValueError(msg)

def load_files(root, fetch):
    raw = root / 'raw'
    raw.mkdir(exist_ok=True, parents=True)
    out = []
    for fn, sha in SOURCES.items():
        series = fn.split('_')[0]
        folder = 'matrix' if 'series_matrix' in fn else 'suppl'
        url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/{folder}/{fn}'
        path = raw / fn
        if not path.exists() and fetch:
            with urllib.request.urlopen(url, timeout=150) as response:
                data = response.read()
            verify(hashlib.sha256(data).hexdigest()==sha, "GEO download changed. Recheck "+series)
            with path.open('xb') as fh:
                fh.write(data)
        verify(path.is_file(),f"Put {fn} under raw/ or pass --fetch to retrieve public GEO data.")
        verify(hashlib.sha256(path.read_bytes()).hexdigest()==sha,"GEO checksum mismatch for "+fn)
        out.append((series,url,sha))
    return pd.DataFrame(out,columns=['accession','public_url','sha256'])

def metadata(path):
    keep = {'time','tumor_purity_pathology','tumor_purity_facets','tumor_purity_consensus',
            'pcr_status','genotype'}
    data = {}
    with gzip.open(path,'rt',encoding='utf-8') as f:
        for row in csv.reader(f,delimiter='\t'):
            if not row: continue
            if row[0]=='!Sample_characteristics_ch1' and row[1].partition(':')[0] in keep:
                key = row[1].partition(':')[0]
                verify(all(v.startswith(key+':') for v in row[1:]),'Metadata field mismatch')
                data[key] = [v.partition(':')[2].strip() for v in row[1:]]
            elif row[0] in ['!Sample_title','!Sample_description']:
                data[row[0][8:]] = row[1:]
    return pd.DataFrame(data)

@dataclass
class Cohort:
    cancer: str
    scenario: str
    t1: pd.DataFrame
    t2: pd.DataFrame
    high: np.ndarray
    score: np.ndarray
    tie: np.ndarray
    doses: np.ndarray | None = None
    complete: np.ndarray | None = None
    def __post_init__(self):
        verify(self.t1.shape==self.t2.shape and self.t1.columns.equals(self.t2.columns), 'Unaligned matrix')
        verify(self.t1.index.equals(self.t2.index) and self.t1.index.is_unique,'Pairing error')
        verify(self.high.dtype==bool and len(self.high)==len(self.score)==len(self.tie)==len(self.t1),'Invalid phenotype')
        verify(np.isfinite(self.score).all() and np.isfinite(self.tie).all(), 'Missing selection signal')
        verify(np.isfinite(self.t1.values).all() and np.isfinite(self.t2.values).all(), 'Non-finite expression')

def breast(raw):
    m=metadata(raw/'GSE123845_series_matrix.txt.gz')
    x=pd.read_csv(raw/'GSE123845_exp_tpm_matrix.csv.gz',index_col=0)
    verify(x.index.is_unique and x.columns.is_unique and m.title.is_unique and set(x.columns)==set(m.title),'Breast RNA mapping')
    verify(x.shape==(30373,227) and x.min().min()>=0 and np.isfinite(x.to_numpy()).all(),'Unexpected breast matrix')
    m['person']=m.title.str.rsplit('_',n=1).str[0]
    verify(m.time.eq('T'+m.title.str[-1]).all() and not m.duplicated(['person','time']).any(),'Breast visit ambiguity')
    verify(m.person.nunique()==136 and m.groupby('person').pcr_status.nunique().eq(1).all(),'Breast response mismatch')
    # Park et al., Fig. 1 and Results: baseline n=112 with 42 pCR and 70 RD.
    # Surgery RNA was obtained only in patients with residual disease.
    verify(m.loc[m.time.eq('T1'),'pcr_status'].value_counts().to_dict()=={'0':42,'1':70}
           and m.loc[m.time.eq('T3'),'pcr_status'].value_counts().to_dict()=={'1':27},'Breast pCR orientation')
    a,b=(m[m.time.eq(k)].set_index('person') for k in ['T1','T2'])
    ids=a.index.intersection(b.index)
    verify(len(ids)==68 and len(b)==88,'Breast pair count')
    y=b.loc[ids,'pcr_status'].eq('0').to_numpy()
    verify(y.sum()==21,'Breast response count')
    X,Y=(np.log2(x[v.loc[ids,'title']].T+1).reset_index(drop=True) for v in (a,b))
    path=b.loc[ids,'tumor_purity_pathology'].astype(float).to_numpy()
    cons=b.loc[ids,'tumor_purity_consensus'].astype(float).to_numpy()
    facets=pd.to_numeric(b.loc[ids,'tumor_purity_facets'],errors='coerce').to_numpy()
    verify(np.isfinite(facets).sum()==61 and ((path>=0)&(path<=1)).all(),'Composition data mismatch')
    verify(np.allclose(cons,np.where(np.isfinite(facets),facets,path),atol=1e-6),'Consensus definition changed')
    return Cohort('Breast','primary',X,Y,y,path,cons)

def colno(letters):
    k=0
    for c in letters: k=k*26+ord(c)-64
    return k

def head_neck(raw):
    m=metadata(raw/'GSE281729_series_matrix.txt.gz')
    path=raw/list(SOURCES)[-1]
    with gzip.open(path,'rt',encoding='utf-8') as fh:
        # Skip the first line altogether. Do not retain initials or demographic variables.
        rows={r[1].strip():[v.strip() for v in r[2:]] for r in islice(csv.reader(fh,delimiter='\t'),1,14)
              if r[1].strip() in ('Time Point','Doses','Primary Path Response','%Primary Response','GEO Files (paired-end seq)')}
    data=pd.read_csv(path,sep='\t',skiprows=13,index_col=1,low_memory=False).iloc[:,1:]
    verify(data.shape==(18459,67) and data.index.is_unique and data.columns.is_unique, 'Head-neck shape')
    verify(data.min().min()>=0 and np.isfinite(data.to_numpy()).all(),'Invalid log2 expression')
    verify(np.array_equal(m.description.str.split().str[-1].map(colno),np.arange(3,70)), 'Column map')
    titles=m.title.str.split().str[0]
    filenames=pd.Series(rows['GEO Files (paired-end seq)']).str.replace(r'[\s_]RNASeq.*$','',regex=True)
    verify(filenames.equals(titles), 'Sample names disagree between source files')
    verify(('NI_'+data.columns.str.replace(r'\+AM12$','',regex=True)==titles).all(),'Matrix header mismatch')
    sub=titles.str.split('_').str[2].astype(int)
    verify(m.genotype.str.split().str[1].astype(int).eq(sub).all(),'Subject key mismatch')
    paired=~m.title.str.contains('Not a matched pair',regex=False)
    verify(paired.sum()==60 and sub[paired].nunique()==30,'Head-neck pair count')
    meta=pd.DataFrame({'person':sub, 'geo':m.title.str.contains('Surgery'),
                       'doses':pd.to_numeric(pd.Series(rows['Doses']),errors='coerce'),
                       'matrix':pd.Series(rows['Time Point']).eq('Post'),
                       'class':pd.Series(rows['Primary Path Response']).str.lower(),
                       'pct':pd.to_numeric(pd.Series(rows['%Primary Response']).str.rstrip('%'),errors='coerce')})[paired]
    for col in ('geo','matrix'):
        verify(not meta.duplicated(['person',col]).any() and meta[col].sum()==30,'Duplicate visit')
    verify(m.genotype[paired].str.contains('second').eq(meta.geo).all(),'Visit order mismatch')
    verify(meta.groupby('person').pct.nunique().eq(1).all() and meta.pct.between(0,100).all(), 'pTR percent')
    verify(meta.groupby('person').doses.nunique().eq(1).all() and meta.doses.isin([1,2]).all(),'Dose mismatch')
    meta['high']=meta.pct.ge(20)
    verify(meta['class'].isin(['cr','r']).eq(meta.high).all(), 'pTR category mismatch')
    label=m.title[meta.index[meta.geo]].str.extract(r'Primary Path Response_([^\]]+)')[0].str.lower().str.replace('respoder','responder')
    mapping={'minor responder':'min resp','non-responder':'nr','responder':'r','complete responder':'cr'}
    verify(label.map(mapping).eq(meta.loc[meta.geo,'class']).all(), 'GEO primary pathology mismatch')
    bad=meta[meta.geo!=meta.matrix].person.unique()
    verify(len(bad)==1,'Unexpected number of visit conflicts')
    cohorts=[]
    for scenario,key in [('primary','geo'),('include_by_GEO','geo'),('include_by_matrix','matrix')]:
        z=meta[~meta.person.isin(bad)] if scenario=='primary' else meta
        i,j=[z[z[key].eq(visit)].sort_values('person') for visit in (False,True)]
        verify(np.array_equal(i.person,j.person) and np.array_equal(i.high,j.high),'HNSCC visit alignment')
        X,Y=[data.iloc[:,t.index].T.reset_index(drop=True) for t in [i,j]]
        score=Y[BASAL].mean(axis=1).to_numpy()
        verify(len(np.unique(score))==len(score),'Unexpected score tie')
        cohorts.append(Cohort('HNSCC',scenario,X,Y,j.high.to_numpy(),score,np.zeros_like(score),
                              j.doses.to_numpy(),j.pct.eq(100).to_numpy()))
    return cohorts

def calibration(cohorts):
    rows=[]
    for c in cohorts:
        if c.scenario!='primary':continue
        x=c.t1.MKI67
        d=c.t2.MKI67-x
        ref=(c.t2[REFERENCE]-c.t1[REFERENCE]).mean(axis=1)
        rows.append([c.cancer,len(x),x.std(ddof=1),d.std(ddof=1),np.corrcoef(x,c.score)[0,1],ref.mean(),ref.std(ddof=1)])
    return pd.DataFrame(rows,columns=['cancer','n','sd_baseline','sd_delta','rho_baseline_postsignal',
                                     'delta_reference','sd_reference_delta'])

def initialize():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,default=Path.cwd(),help='Analysis folder containing raw/ and receiving aggregate outputs')
    parser.add_argument('--fetch',action='store_true',help='Retrieve missing public processed files from GEO over HTTPS')
    args=parser.parse_args()
    root=args.root.resolve()
    sources=load_files(root,args.fetch)
    out=root/'public'
    out.mkdir(exist_ok=True)
    cohorts=[breast(root/'raw'),*head_neck(root/'raw')]
    sources.to_csv(out/'external_sources.tsv',sep='\t',index=False)
    calibration(cohorts).to_csv(out/'calibration.tsv',sep='\t',index=False,float_format='%.10g')
    return root,out,cohorts

if __name__=='__main__':
    root,out,cohorts=initialize()
    print(calibration(cohorts).to_string(index=False))
