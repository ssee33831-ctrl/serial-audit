"""Fixed-matrix patient bootstrap and joint selection decomposition. Use a local working directory."""
from pathlib import Path
import sys
import numpy as np, pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
SEED=20261213
B=10000
genes='CALR CD24 TAPBP CLDN4 PRDX4 IDO1 DST PSMB8 PSMB10 EFEMP1 FOSB A2ML1 IRF1 CEACAM6 ALDH1A3'.split()
epi='EPCAM CDH1 KRT18 KRT19 DSG3 DSC2 SERPINB5 CLDN7 PKP3'.split()
def read(p,**kw):return pd.read_csv(p,sep='\t',**kw)
def save(df,p):
    p.parent.mkdir(parents=True,exist_ok=True)
    df.to_csv(p,index=False,sep='\t',float_format='%.12g',na_rep='NA')
def rng_draws(ii,jj):
    rng=np.random.default_rng(SEED)
    return [rng.choice(idx,(B,len(idx))) for idx in (ii,jj)]
def effect(a,b):
    df=a.shape[-1]+b.shape[-1]-2
    pooled=np.sqrt(((a.shape[-1]-1)*a.var(-1,ddof=1)+(b.shape[-1]-1)*b.var(-1,ddof=1))/df)
    return (1-3/(4*df-1))*(a.mean(-1)-b.mean(-1))/np.where(pooled>1e-10,pooled,np.nan)
def interval(x):
    x=x[np.isfinite(x)]
    return np.quantile(x,[.025,.975]) if x.size else (np.nan,np.nan)
def welch(a,b):
    if not np.isfinite(np.r_[a,b]).all() or (a.var()+b.var())==0:
        return a.mean()-b.mean(),np.nan,np.nan,np.nan
    w=ttest_ind(a,b,equal_var=False)
    return a.mean()-b.mean(),*w.confidence_interval(),w.pvalue
def normalise(X):
    m=X.sum(axis=0)
    return np.log2(1+1e6*X/m.where(m>1e-8))
def inputs(base):
    p=base/'InstaPrism_Expression'
    md=read(p/'scores.tsv')
    assert len(md)==42 and md.id.is_unique and md['case'].nunique()==21 and md.non_pCR.isin([0,1]).all()
    assert md.time.to_list()==['T1']*21+['T2']*21 and md['case'][:21].is_unique
    assert md[['case','non_pCR']][:21].equals(md[['case','non_pCR']][21:].reset_index(drop=True))
    def matrix(fn):
        x=read(fn,index_col=0)
        assert x.index.is_unique and np.array_equal(x.columns,md.id) and np.isfinite(x.values).all() and x.min().min()>=0
        return x
    Y=matrix(p/'inputs/naci.tsv.gz')
    R=matrix(p/'inputs/recon.tsv.gz')
    assert Y.shape==(17970,42) and R.shape==Y.shape and set(R.index)==set(Y.index)
    assert np.allclose(R.sum(),1e6,rtol=1e-7)
    A=matrix(p/'Z_default.tsv.gz')
    U=matrix(p/'Z_unfiltered.tsv.gz')
    assert set(A.index)<=set(U.index)<=set(Y.index)
    common=Y.index.intersection(R.index).intersection(A.index).intersection(U.index)
    assert set(epi)<=set(common)
    scales={};cov=[]
    for prefix in ('','Common_'):
        for k,z in [('Tissue',Y),('Reconstructed',R),('IP_default',A),('IP_unfiltered',U)]:
            f=z.loc[common] if prefix else z
            # Original tissue inputs already use the mapped 19,735-gene denominator.
            x=np.log2(1+f) if k=='Tissue' and prefix=='' else normalise(f)
            if k.startswith('IP_'):
                x.loc[:,~md['ok_'+k[3:]].to_numpy(dtype=bool)]=np.nan
            scales[prefix+k]=x.reindex(genes).T.to_numpy()
            if k=='Tissue':
                scales[prefix+'Epi9']=scales[prefix+k]-x.loc[epi].mean(axis=0).to_numpy()[:,None]
            for gene in genes:
                cov.append(dict(scale=prefix+k,gene=gene,denominator_genes=19735 if k=='Tissue' and prefix=='' else len(f),
                                measured=gene in f.index,finite=int(x.loc[gene].notna().sum()) if gene in f.index else 0,
                                zero_profiles=int((x.loc[gene]==0).sum()) if gene in f.index else np.nan))
    save(pd.DataFrame(cov),base/'Paired_Contrasts/Coverage.tsv')
    # Gene order alone must not generate a confidence interval for the identical scale.
    if set(common)==set(A.index):
        assert np.allclose(scales['Common_IP_default'],scales['IP_default'],rtol=0,atol=1e-12,equal_nan=True)
        scales['Common_IP_default']=scales['IP_default']
    return md,scales
def compare(base,md,scales):
    ii,jj=[np.where(md.non_pCR.to_numpy()[:21]==m)[0] for m in (1,0)]
    assert (len(ii),len(jj))==(16,5)
    I,J=rng_draws(ii,jj)
    results=[];shifts=[];ranges=[];individual=[]
    for col,gene in enumerate(genes):
        for time in ('T1','T2','Change'):
            profiles={};gs={};boots={}
            for scale,X in scales.items():
                u,v=X[:,col].reshape(2,21)
                x={'T1':u,'T2':v,'Change':v-u}[time]
                a,b=x[ii],x[jj]
                d,l,h,p=welch(a,b)
                G=effect(a,b); Bg=effect(x[I],x[J])
                profiles[scale]=x;gs[scale]=G;boots[scale]=Bg
                results.append(['All',gene,scale,time,np.isfinite(a).sum(),np.isfinite(b).sum(),a.mean(),b.mean(),d,l,h,G,*interval(Bg),
                                np.isfinite(Bg).sum(),p,a.std(ddof=1),b.std(ddof=1)])
                ds=[];gg=[]
                for n in range(21):
                    an,bn=x[ii[ii!=n]],x[jj[jj!=n]]
                    ds.append(an.mean()-bn.mean());gg.append(effect(an,bn))
                    individual.append([gene,scale,time,md['case'][n],ds[-1],gg[-1]])
                ranges.append([gene,scale,time,min(ds),max(ds),min(gg),max(gg),sum(np.sign(ds)!=np.sign(d)) if np.isfinite(d) else np.nan])
            for scale,x in profiles.items():
                pre='Common_' if scale.startswith('Common_') else ''
                k=scale.removeprefix(pre)
                comparators=[]
                if k!='Tissue': comparators.append(pre+'Tissue')
                if k.startswith('IP_'):comparators.append(pre+'Reconstructed')
                if k=='IP_unfiltered':comparators.append(pre+'IP_default')
                if pre:comparators.append(k)
                for other in comparators:
                    dx=x-profiles[other];d,l,h,pp=welch(dx[ii],dx[jj])
                    if not (k.startswith('IP_') and other==pre+'Reconstructed'):
                        pp=np.nan
                    bg=boots[scale]-boots[other]
                    shifts.append([gene,time,scale,other,d,l,h,gs[scale]-gs[other],*interval(bg),np.isfinite(bg).sum(),pp])
    z=pd.DataFrame(results,columns='set gene scale time n_non n_pCR mean_non mean_pCR difference low high g g_lo g_hi valid p sd_non sd_pCR'.split())
    z['q_p']=z.groupby(['scale','time']).p.transform(lambda a:multipletests(a.fillna(1),method='fdr_bh')[1]).where(z.p.notna())
    path=base/'Paired_Contrasts'
    save(z,path/'Contrasts.tsv')
    shifts=pd.DataFrame(shifts,columns='gene time scale comparator delta_log_contrast lo hi delta_g dg_lo dg_hi valid p'.split())
    shifts['q_p']=shifts.groupby(['scale','comparator','time']).p.transform(lambda a:multipletests(a.fillna(1),method='fdr_bh')[1]).where(shifts.p.notna())
    save(shifts,path/'LinkedShifts.tsv')
    save(pd.DataFrame(ranges,columns='gene scale time min_difference max_difference min_g max_g sign_change_omissions'.split()),path/'LOO_ranges.tsv')
    save(pd.DataFrame(individual,columns='gene scale time omitted difference g'.split()),path/'LOO_internal.tsv')
    print(z.query("time=='T2' and gene in ['CEACAM6','ALDH1A3']").round(5).to_string(index=False))
    # Fixed original score threshold applied anew to each linked pair of draws
    def contrast(x,i,j,keep):
        def avg(ix):
            k=keep[ix]
            return (k*x[ix]).sum(axis=-1)/np.maximum(k.sum(axis=-1),1)
        return avg(i)-avg(j)
    def distinct(idx,keep):
        ids=np.sort(np.where(keep[idx],idx,-1),axis=1)
        return ((ids[:,1:]!=ids[:,:-1])&(ids[:,1:]>=0)).sum(axis=1)+(ids[:,0]>=0).astype(int)
    sel=[];allrows=np.ones(21,bool)
    for cutoff in [.1,.15,.2,.25,.3]:
        keep=md.project.to_numpy()[21:]>=cutoff
        n,m=keep[ii].sum(),keep[jj].sum()
        ok=(keep[I].sum(axis=1)>=2)&(keep[J].sum(axis=1)>=2)&(min(n,m)>=2)
        uniq=(distinct(I,keep)>=2)&(distinct(J,keep)>=2)&ok
        lo,hi=confint_proportions_2indep(5-m,5,16-n,16,method='newcomb',compare='diff')
        assert np.all(uniq<=ok)
        for col,gene in enumerate(genes):
            u,v=scales['Tissue'][:,col].reshape(2,21)
            dd={}
            for name,x in [('T1',u),('T2',v),('Change',v-u)]:
                full=contrast(x,ii,jj,allrows)
                ret=contrast(x,ii,jj,keep) if min(n,m)>=2 else np.nan
                ds=contrast(x,I,J,keep)-contrast(x,I,J,allrows)
                dd[name]=ds
                sel.append([cutoff,gene,name,full,ret,ret-full,*interval(ds[ok]),int(ok.sum()),int(uniq.sum()),*interval(ds[uniq]),n,m,
                            (5-m)/5-(16-n)/16,lo,hi,B-int(ok.sum()) if min(n,m)>=2 else np.nan,B if min(n,m)>=2 else 0])
            assert np.allclose(dd['Change'],dd['T2']-dd['T1'],atol=1e-10)
    out=pd.DataFrame(sel,columns='rule gene component all retained shift low high valid valid_distinct low_distinct high_distinct n_non n_pCR exclusion_diff exclusion_low exclusion_high failed attempted'.split())
    save(out,base/'Selection_Decomposition/Selection.tsv')
    print(out.query("gene=='CEACAM6' and rule==0.1").round(6).to_string(index=False))
if __name__=='__main__':
    root=Path(sys.argv[1])
    compare(root,*inputs(root))
