"""Compare two fresh fits (full and 23 assignments omitted), compute fixed-fit deletion diagnostics."""
import argparse
import sys
from pathlib import Path
import pandas as pd
import numpy as np

def save(rows,cols,stem):
    pd.DataFrame(rows,columns=cols.split()).to_csv(out/(stem+'.tsv'),sep='\t',index=False,float_format='%.12g')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ['audit','full','reduced','output']:
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    sys.path.insert(0,str(args.audit.resolve()))
    import naci
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    m,mat,ref=naci.read_inputs(args.full)
    z=pd.read_csv(args.reduced/'scores.tsv',sep='\t').sort_values(['time','case']).reset_index(drop=True)
    keys=['id','time','case','non_pCR']
    assert m[keys].equals(z[keys])
    assert z[['ok_default','ok_unfiltered']].all().all()
    t,mc,rc,loo,panel=[],[],[],[],[]
    num=lambda x:int(np.count_nonzero(x))
    for time in ['T1','T2']:
        idx=m.time.eq(time)
        non=m.loc[idx,'non_pCR'].to_numpy(dtype=bool)
        for method in ['project','IP_default','IP_unfiltered']:
            f=m.loc[idx,method].to_numpy()
            g=z.loc[idx,method].to_numpy()
            assert np.isfinite(f).all() and np.isfinite(g).all()
            for cut in [.10,.15,.20,.25,.30]:
                x=f<cut
                y=g<cut
                t.append([time,method,cut,num(x&~non),num(x&non),num(~x&~non),num(~x&non),num(x!=(m.loc[idx,'project'].to_numpy()<cut))])
                mc.append([time,method,cut,len(f),np.abs(f-g).max(),num(x!=y),num(y&~non),num(y&non)])
    save(t,'time method threshold excl_pCR excl_non kept_pCR kept_non discordant','IPRetention')
    save(mc,'time method threshold specimens max_absolute_score_change changed_members excluded_pCR_reduced excluded_non_reduced','annotation_check')
    prof=[naci.scales(m,mat,k) for k in (False,True)]
    epi=prof[0]['Epi9','Reference']
    rank={'T2 score':m.project.to_numpy()[21:],'T2 Epi9':epi[1],'Epi9 change':epi[1]-epi[0]}
    for k in [3,7,10,14,17]:
        for label,x in rank.items():
            assert len(np.unique(x))==len(x)
            omitted=non[np.argsort(x)[:k]]
            rc.append([k,label,num(~omitted),num(omitted)])
    save(rc,'excluded ordering pCR non_pCR','RankCurve')
    for gene in naci.PANEL:
        for ti,time in enumerate(naci.TIMES):
            for prefix,profile in zip(['','Common_'],prof):
                for scale in ['Tissue','Epi9','Reconstructed','IP_default','IP_unfiltered']:
                    a,b=profile[gene,scale]
                    x=[a,b,b-a][ti]
                    d=x[non].mean()-x[~non].mean()
                    pairs=[]
                    for j in range(len(x)):
                        keep=np.arange(len(x))!=j
                        u,v=x[non&keep],x[~non&keep]
                        df=len(u)+len(v)-2
                        sp=np.sqrt(((len(u)-1)*u.var(ddof=1)+(len(v)-1)*v.var(ddof=1))/df)
                        delta=u.mean()-v.mean()
                        pairs.append((delta,(1-3/(4*df-1))*delta/sp))
                    ds,gs=np.array(pairs).T
                    loo.append([gene,prefix+scale,time,min(ds),max(ds),min(gs),max(gs),num(np.sign(ds)!=np.sign(d))])
    save(loo,'gene scale time min_difference max_difference min_g max_g sign_change_omissions','LOO_ranges')
    for scope,pr in zip(['native','common'],prof):
        for time in naci.TIMES:
            def effect(gene,scale):
                x=dict(naci.visit_arrays(pr[gene,scale]))[time]
                return x[non].mean()-x[~non].mean()
            for scale in ['Epi9','Reconstructed','IP_default','IP_unfiltered']:
                flip=[g for g in naci.PANEL if np.sign(effect(g,scale))!=np.sign(effect(g,'Tissue'))]
                panel.append([scope,time,scale,len(naci.PANEL),len(flip),','.join(flip)])
    save(panel,'universe time measure n changed genes','panel_replay')
