"""Count-matched random deletion reference. Uses only local licensed input matrices.
Usage: python cross_trial.py --naci INPUTS --raw GEO --external EXTERNAL_CODE --out OUT
"""
from pathlib import Path
import itertools,math,sys,argparse
import numpy as np
import pandas as pd
from scipy.special import comb

def deletions(is_high,retained,rng):
    lists=[];state_count=1
    for group in [False,True]:
        ix=np.where(is_high==group)[0]
        m=int(sum(retained[ix]))
        assert m>=2
        state_count*=math.comb(len(ix),m)
        lists.append((ix,m))
    exact=state_count<=100000
    B=state_count if exact else 10000
    W=np.zeros((B,len(is_high)))
    for i,(ix,m) in enumerate(lists):
        if exact:
            options=np.asarray(list(itertools.combinations(ix,m)))
            if i==0: sel=np.repeat(options,B//len(options),axis=0)
            else: sel=np.tile(options,(B//len(options),1))
        else:
            sel=ix[np.argsort(rng.random((B,len(ix))),axis=1)[:,:m]]
        W[np.arange(B)[:,None],sel]=1./m
        W[:,ix]-=1/len(ix)
        if i:W[:,ix]*=-1
    return W,exact

def audit(c,genes,out,seed):
    rows=[]
    high=c.high
    rng=np.random.default_rng(seed)
    order=np.lexsort((c.tie,c.score))
    baseline=c.t1[genes].values
    follow=c.t2[genes].values
    dd=follow-baseline
    s=(c.t2[REF]-c.t1[REF]).mean(axis=1).to_numpy()
    matrices={'baseline':baseline,'followup':follow,'change':dd,'relative_change':dd-s[:,None]}
    for q in [10,20,30]:
        k=math.floor(len(order)*q/100+.5)
        keep=np.ones(len(high),bool);keep[order[:k]]=False
        def contrast(mask):
            w=(mask&~high).astype(float)/sum(mask&~high)-(mask&high).astype(float)/sum(mask&high)
            return w
        A=contrast(np.ones(len(high),bool));R=contrast(keep); shift=R-A
        W,exact=deletions(high,keep,rng)
        for t,M in matrices.items():
            clinical=M.T@shift
            gram=(M@M.T)/len(genes)
            ref=np.sqrt(np.maximum(0,((W@gram)*W).sum(axis=1)))
            expected=sum((1/sum(f&keep)-1/sum(f))*M[f].var(0,ddof=1).mean() for f in [high,~high])
            if exact: np.testing.assert_allclose((ref**2).mean(),expected,atol=1e-10)
            ref_rms=np.sqrt(expected)
            rms=np.sqrt((clinical**2).mean())
            np.testing.assert_allclose(rms,np.sqrt(shift@gram@shift),atol=1e-10)
            rows.append(dict(cancer=c.cancer,excluded_pct=q,measurement=t,genes=len(genes),retained=keep.sum(),kept_high=sum(high&keep),kept_low=sum(~high&keep),
                median_abs=np.median(abs(clinical)),rms=rms,reference_rms=ref_rms,ratio=rms/ref_rms,
                ref_p025=np.quantile(ref,.025),ref_median=np.median(ref),ref_p975=np.quantile(ref,.975),draws=len(W),enumerated=exact,
                ref_at_least_observed=sum(ref>=rms-1e-10),IRF1=clinical[genes.index('IRF1')],MKI67=clinical[genes.index('MKI67')]))
            if c.cancer=='HNSCC' and q==20:
                pool=np.where(high & (c.doses==2))[0]
                assert len(pool)==9 and np.all(keep[~(high & (c.doses==2))])
                W2=[]
                for drop in itertools.combinations(pool,6):
                    kr=np.ones(len(high),bool);kr[list(drop)]=False
                    W2.append(contrast(kr)-A)
                V=np.asarray(W2);norm=np.sqrt(((V@gram)*V).sum(axis=1))
                rows[-1].update(dose_draws=len(norm),dose_at_least_observed=int(sum(norm>=rms-1e-10)),
                    dose_p025=np.quantile(norm,.025),dose_p975=np.quantile(norm,.975),
                    dose_rms=np.sqrt((norm**2).mean()))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['naci','raw','external','out']:p.add_argument('--'+n,required=True,type=Path)
    args=p.parse_args()
    sys.path.insert(0,str(args.external))
    from external_inputs import Cohort,breast,head_neck,REFERENCE as REF,load_files
    from external_analysis import common_genes
    load_files(args.raw.parent,False)
    md=pd.read_csv(args.naci/'naci_meta.tsv',sep='\t')
    m=md.query("time=='T1'").set_index('case');f=md.query("time=='T2'").set_index('case').loc[m.index]
    assert len(m)==21 and m.non_pCR.equals(f.non_pCR) and m.index.is_unique and f.index.is_unique
    Y=pd.read_csv(args.naci/'naci.tsv.gz',index_col=0,sep='\t')
    take=lambda visit:np.log2(Y[visit.id].T+1).reset_index(drop=True)
    c=Cohort('Cervix','primary',take(m),take(f),m.non_pCR.values==0,f.project.values,np.zeros(21))
    cohorts=[c,breast(args.raw)]+[v for v in head_neck(args.raw) if v.scenario=='primary']
    from external_inputs import calibration
    pooled=calibration(cohorts)
    locked=pd.read_csv(Path(__file__).with_name('calibration.tsv'),sep='\t')
    pd.testing.assert_frame_equal(pooled,locked,check_exact=False,atol=1e-8,rtol=1e-7)
    args.out.mkdir(exist_ok=True,parents=True)
    pooled.to_csv(args.out/'calibration.tsv',index=False,sep='\t',float_format='%.12g')
    genes=common_genes(cohorts)
    rows=[]
    for i,item in enumerate(cohorts):rows.extend(audit(item,genes,args.out,12152026+i))
    tab=pd.DataFrame(rows)
    args.out.mkdir(exist_ok=True,parents=True)
    tab.to_csv(args.out/'common_random_reference.tsv',index=False,sep='\t',float_format='%.11g')
    pd.DataFrame(dict(symbol=genes)).to_csv(args.out/'common_symbols.tsv',index=False,sep='\t')
    print(tab.query("excluded_pct==20").round(3).to_string(index=False))
