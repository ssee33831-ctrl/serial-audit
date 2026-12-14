"""Check aggregate arithmetic without patient data. Pass the supplementary tables ZIP as argument."""
import sys, zipfile, io
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind_from_stats
from statsmodels.stats.proportion import confint_proportions_2indep
from statsmodels.stats.multitest import multipletests

def check(path):
    with zipfile.ZipFile(path) as archive:
        assert archive.testzip() is None
        def get(k):
            return pd.read_csv(io.BytesIO(archive.read(k+'.tsv')),sep='\t')
        index=get('Index')
        assert len(index)==index.file.nunique()==93
        assert set(index.file)==set(archive.namelist())-{'Guide.txt','Index.tsv'}
        for row in index.itertuples():
            tab=get(row.file[:-4])
            assert tab.shape==(row.rows,row.columns)
            assert ','.join(tab.columns)==row.fields
        mp=get('S8_Paired/ProgrammeMap')
        mp_all=mp.loc[mp.programme.eq('FAN_MP1_OXPHOS_RNA')]
        assert set(mp_all.series)=={'naci','gse297038'} and mp_all.defined.eq(30).all()
        mp_base=mp_all.loc[~mp_all.method.str.startswith('benign11')]
        assert mp_base.used.eq(mp_base.series.map({'naci':15,'gse297038':28})).all()
        assert mp.genes.str.split('|',regex=False).map(lambda x: len(set(x))).eq(mp.used).all()
        prefix='S10_Reconstruction/'
        stats=get(prefix+'Contrasts')
        key=['gene','scale','time']
        assert len(stats)==450 and not stats.duplicated(key).any()
        assert stats.gene.nunique()==15 and stats.scale.nunique()==10
        assert set(stats.time)=={'T1','T2','Change'}
        np.testing.assert_allclose(stats.difference,stats.mean_non-stats.mean_pCR,atol=1e-9)
        df=stats.n_non+stats.n_pCR-2
        pooled=np.sqrt(((stats.n_non-1)*stats.sd_non**2+(stats.n_pCR-1)*stats.sd_pCR**2)/df)
        gg=(1-3/(4*df-1))*stats.difference/pooled.where(pooled>1e-10)
        np.testing.assert_allclose(stats.g,gg,atol=1e-8)
        p=ttest_ind_from_stats(stats.mean_non,stats.sd_non,stats.n_non,
                              stats.mean_pCR,stats.sd_pCR,stats.n_pCR,equal_var=False).pvalue
        np.testing.assert_allclose(stats.p,p,atol=1e-8)
        q=stats.groupby(['scale','time']).p.transform(lambda p:multipletests(p.fillna(1),method='fdr_bh')[1]).where(stats.p.notna())
        np.testing.assert_allclose(stats.q_p,q,atol=1e-8)
        link=get(prefix+'LinkedShifts')
        assert len(link)==855 and not link.duplicated(key+['comparator']).any()
        base=stats.set_index(key)[['difference','g']]
        left=base.loc[pd.MultiIndex.from_frame(link[key])].values
        right=base.loc[pd.MultiIndex.from_frame(link[['gene','comparator','time']])].values
        np.testing.assert_allclose(left-right,link[['delta_log_contrast','delta_g']],atol=1e-8)
        sel=get(prefix+'Selection')
        assert len(sel)==225
        np.testing.assert_allclose(sel['shift'],sel.retained-sel['all'],atol=1e-8)
        shifts=sel.pivot(index=['gene','rule'],columns='component',values='shift')
        np.testing.assert_allclose(shifts.Change,shifts.T2-shifts.T1,atol=1e-8)
        ok=(sel.n_non>=2)&(sel.n_pCR>=2)
        assert sel.loc[~ok,['retained','shift','low','high']].isna().all().all()
        assert (sel.loc[ok,'valid']+sel.loc[ok,'failed']==sel.loc[ok,'attempted']).all()
        assert (sel.valid_distinct<=sel.valid).all()
        post=get(prefix+'Crossed')
        assert len(post)==18 and set(post.score)=={'project','IP_default'}
        assert post.cutoff.eq(.10).all() and post.marker.eq('CEACAM6').all()
        assert post.draws.eq(10000).all() and post.kept_pCR.eq(3).all()
        assert post.kept_non.eq(post.score.map({'project':14,'IP_default':15})).all()
        for score,x in post.groupby('score'):
            assert len(x)==x.term.nunique()==9
            m=x.set_index('term').contrast
            for key in ['tissue','relative','scale']:
                np.testing.assert_allclose(m['retained_'+key]-m['all_'+key],m['selection_'+key],atol=1e-9)
            for panel in ['all','retained']:
                np.testing.assert_allclose(m[panel+'_relative']-m[panel+'_tissue'],m[panel+'_scale'],atol=1e-9)
            np.testing.assert_allclose(m.selection_relative-m.selection_tissue,m.selection_scale,atol=1e-9)
            assert x.usable.eq(9163).all()
            if score=='project':
                y=sel[(sel.rule==.10)&(sel.gene=='CEACAM6')&(sel.component=='Change')]
                assert len(y)==1 and y.valid.iloc[0]==9163 and y.failed.iloc[0]==837
                cols=['contrast','conditional_low','conditional_high']
                np.testing.assert_allclose(x.loc[x.term=='selection_tissue',cols].values,
                                           y[['shift','low','high']].values,atol=1e-9)
        q=get(prefix+'ClusterSensitivity')
        np.testing.assert_allclose(q.study_MAE-q.IP_LODO_MAE,q.study_minus_IP,atol=1e-9)
        ep=get(prefix+'ExactPermutation_HL')
        assert len(ep)==18 and (ep.perm_mode=='exact').all() and set(ep.n_combinations)=={20349,680}
        ops=get('S2_Benchmark/outcome_prior_shrinkage')
        assert len(ops)==27 and np.allclose(ops.mean_f_non_pcr,0.45) and np.allclose(ops.mean_f_pcr,0.12)
        rules=get('S9_Audit/AuditRules')
        for row in rules.itertuples():
            diff=row.excluded_pCR/5-row.excluded_non/16
            lo,hi=confint_proportions_2indep(row.excluded_pCR,5,row.excluded_non,16,method='newcomb',compare='diff')
            np.testing.assert_allclose([diff,lo,hi],[row.exclusion_difference,row.low,row.high],atol=1e-8)
    print('PASS',len(index),'tables,',len(stats),'contrasts,',len(link),'linked shifts,',len(sel),'selection summaries,',len(rules),'exclusion rules,',len(post),'crossed rows and MP1 coverage.')

if __name__=='__main__':
    check(Path(sys.argv[1]))
