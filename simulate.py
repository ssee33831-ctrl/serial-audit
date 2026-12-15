"""Outcome-blind marginal calibration and synthetic stress tests.
Usage: python simulate.py --out RESULTS  (requires calibration.tsv beside this file)
All coefficients defining treatment, mixtures, clearance and selection are hypothetical.
"""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from scipy.stats import t,norm
SEED=20261215
# name, shift of response-group eligibility score, residual-state contrast, tissue
# composition contrast, latent loading on change, reference contrast, reference loading,
# random screen, stratifier independent of biology, induced clearance
SCENARIOS=[
('Null',0,0,0,0,0,0,0,0,0),
('Random exclusion',1,.40,.35,.65,.55,.60,1,0,0),
('Regression',1,.40,.35,.65,.55,.60,0,0,0),
('Immune influx',1,.00,-.45,-.60,.55,.60,0,0,0),
('Benign admixture',.65,-.30,.30,.60,-.40,-.55,0,0,0),
('Intrinsic shift',0,.65,0,0,0,0,0,1,0),
('Clearance',1,.40,.35,.65,.55,.60,0,0,1)]
B=1000
def moments(x,mask,cut):
    def group(y,k):
        n=k.sum(axis=1);n0=np.maximum(n,1); m=(y*k).sum(axis=1)/n0
        var=(((y-m[:,None])**2*k).sum(axis=1)/np.maximum(n-1,1))/n0
        return n,m,var
    n,m,a=group(x[:,:cut],mask[:,:cut]);l,z,b=group(x[:,cut:],mask[:,cut:])
    d=m-z; d[(n<2)|(l<2)]=np.nan
    se=np.sqrt(a+b)
    df=(a+b)**2/np.maximum(a*a/np.maximum(n-1,1)+b*b/np.maximum(l-1,1),1e-16)
    return d,se,df
def run(out):
    rng=np.random.default_rng(SEED)
    p=pd.read_csv(Path(__file__).with_name('calibration.tsv'),sep='\t')
    rows=[];part=[]
    for site in p.itertuples():
      for n in [20,50,100,200]:
       for pr in [.2,.5]:
        cut=int(n*(1-pr)); h=np.arange(n)>=cut
        for name,a,theta,mu,beta,ref,kappa,random,independent,zero in SCENARIOS:
            # z is a latent cellularity coordinate within an outcome group.
            draws=rng.normal(size=(7,B,n))
            if name=='Random exclusion': twin=draws
            if name=='Regression': draws=twin
            z,e,w,u,v,err,rr=draws
            rho=0 if independent else site.rho_baseline_postsignal
            x=site.sd_baseline*(rho*z+np.sqrt(1-rho*rho)*e)
            sig=site.sd_delta
            intrinsic=-theta*h+sig*np.sqrt(1-beta*beta)*u
            mix=-mu*h+sig*beta*z
            change=intrinsic+mix
            denom=site.delta_reference-ref*h+site.sd_reference_delta*(kappa*z+np.sqrt(1-kappa*kappa)*w)
            score=z-a*h
            keep=score>=norm.ppf(.2)
            if random:
                # Same excluded count per simulated trial, uniformly shuffled over patients.
                keep=np.argsort(np.argsort(rr,axis=1),axis=1)<keep.sum(axis=1,keepdims=True)
            all_=np.ones_like(keep)
            avail=(score>=-1.6) if zero else all_
            reconstructed=intrinsic+.25*mix+.20*sig*err
            full=moments(change,all_,cut)[0]
            native=moments(change,keep,cut)[0]
            base=moments(x,keep,cut)[0]-moments(x,all_,cut)[0]
            t2=moments(x+change,keep,cut)[0]-moments(x+change,all_,cut)[0]
            scale=moments(change-denom,all_,cut)[0]-full
            selected=moments(change-denom,keep,cut)[0]
            inter=selected-native-scale
            sel=native-full
            assert np.nanmax(abs(t2-base-sel))<1e-10
            info=dict(cancer=site.cancer,n=n,response=pr,scenario=name)
            def rms(y):return np.sqrt(np.nanmean(y*y))
            part.append(dict(**info,replicates=B,valid=np.isfinite(sel).sum(),rate_excl_low=(~keep[:,:cut]).mean(),rate_excl_high=(~keep[:,cut:]).mean(),
                lost_reconstruction=(~avail).mean(),mean_scale=np.mean(scale[np.isfinite(sel)]),mean_selection=np.nanmean(sel),mean_interaction=np.nanmean(inter),
                mean_baseline_change=np.nanmean(base),mean_second_visit_change=np.nanmean(t2),
                rmse_T2_only=rms(t2-sel),rmse_ignore_interaction=rms(inter),
                rmse_full_accounting=rms((t2-base)+scale+inter-(selected-full)),
                mean_shift_all_to_final=np.nanmean(selected-full),rate_abs_baseline_gt_025=np.nanmean(abs(base[np.isfinite(base)])>.25)))
            for method,values,mask,true,target in [
                ('Whole / all',change,all_,theta+mu,'whole'),
                ('Whole / retained',change,keep,theta+mu,'whole'),
                ('Relative / all',change-denom,all_,theta+mu-ref,'relative'),
                ('Relative / retained',change-denom,keep,theta+mu-ref,'relative'),
                ('Reconstructed / evaluable',reconstructed,avail,theta,'intrinsic'),
                ('Reconstructed / retained',reconstructed,keep&avail,theta,'intrinsic'),
                ('Oracle / evaluable',intrinsic,avail,theta,'intrinsic')]:
                m,s,d=moments(values,mask,cut)
                ok=np.isfinite(m);q=m[ok]-true
                covers=(abs(q)<=s[ok]*t.ppf(.975,d[ok]/1.))
                rows.append(dict(**info,method=method,target=target,true=true,replicates=B,estimable=ok.sum(),unavailable=1-ok.mean(),
                    bias=q.mean(),bias_mcse=q.std(ddof=1)/np.sqrt(len(q)),rmse=rms(q),coverage=covers.mean(),
                    coverage_mcse=covers.std(ddof=1)/np.sqrt(len(q)),direction_error=(m[ok]*true<0).mean() if abs(true)>1e-9 else np.nan))
    out.mkdir(exist_ok=True,parents=True)
    for file,records in [('simulation_performance',rows),('simulation_components',part)]:
        df=pd.DataFrame(records);df.to_csv(out/(file+'.tsv'),sep='\t',index=False,float_format='%.10g')
    assert len(part)==168 and len(rows)==1176
    print('trials',B*len(part),'max four-cell RMSE',max(i['rmse_full_accounting'] for i in part))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);run(p.parse_args().out)
