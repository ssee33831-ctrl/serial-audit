"""Regression tests use only the synthetic input."""
import unittest
import subprocess
from pathlib import Path
import tempfile
import sys
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from serial_audit import audit, LEGACY

ROOT = Path(__file__).resolve().parent


class TestAudit(unittest.TestCase):
    def setUp(self):
        self.d = pd.read_csv(ROOT/'synthetic.tsv', sep='\t')
    def run_audit(self, d=None, **kwargs):
        return audit(self.d if d is None else d, 'DEMO', [.2,.3], **kwargs)
    def test_duplicate(self):
        with self.assertRaises(ValueError): self.run_audit(pd.concat([self.d,self.d.iloc[:1]]))
    def test_discordant(self):
        self.d.loc[0,'non_pCR'] = 1
        with self.assertRaises(ValueError): self.run_audit()
    def test_missing(self):
        df = self.d.drop(0)
        with self.assertRaises(ValueError): self.run_audit(df)
        x = self.run_audit(df, allow_incomplete=True).iloc[0]
        self.assertEqual((x.entered_pCR, x.missing_pair_pCR, x.evaluable_pCR), (3,1,2))
    def test_finite(self):
        for col in ['score', 'epi', 'Tissue_DEMO','Reconstructed_DEMO']:
            for v in ((np.nan,np.inf,-np.inf) if col == 'Tissue_DEMO' else (np.inf,-np.inf)):
                with self.subTest(col=col,v=v):
                    df=self.d.copy()
                    df.loc[0,col]=v
                    with self.assertRaises(ValueError): self.run_audit(df)
    def test_missing_reconstruction_preserves_tissue(self):
        self.d.loc[1,'Reconstructed_DEMO'] = np.nan
        x = self.run_audit()
        row = x[(x.rule==.2) & (x.scale=='Reconstructed')].iloc[0]
        full = x[(x.rule=='All') & (x.scale=='Tissue')].iloc[0]
        self.assertEqual((full.retained_pCR, row.eligible_pCR, row.missing_scale_pCR), (3,2,1))
        self.assertEqual(row.excluded_pCR, 0)
        matched = self.run_audit(self.d.loc[~self.d.case.eq('ex01')])
        r2 = matched[(matched.rule=='All') & (matched.scale=='Tissue')].iloc[0]
        self.assertAlmostEqual(row.all_tissue_change, r2.change)
        self.assertNotAlmostEqual(row.all_tissue_change, full.change)
    def test_missing_reference(self):
        self.d.loc[0, 'epi'] = np.nan
        x = self.run_audit().query("rule == 'All'").set_index('scale')
        self.assertEqual(x.loc['Tissue','retained_pCR'],3)
        self.assertEqual(x.loc['Relative','retained_pCR'],2)
        self.assertEqual(x.loc['Reference','retained_pCR'],2)
    def test_missing_score(self):
        self.d.loc[1,'score'] = np.nan
        x = self.run_audit().query("scale == 'Tissue'").set_index('rule')
        self.assertEqual(x.loc['All','retained_pCR'],3)
        self.assertEqual(x.loc[.2,'missing_score_T2_pCR'],1)
        self.assertEqual(x.loc[.2,'eligible_pCR'],2)
        self.assertEqual(x.loc[.2,'excluded_pCR'],0)
        self.assertAlmostEqual(x.loc[.2,'selection_change'],0)
    def test_crossed(self):
        y = self.run_audit()
        r = y[(y.rule==.2)&(y.scale=='Relative')].iloc[0]
        ref = y[(y.rule==.2)&(y.scale=='Reference')].iloc[0]
        for k in ['T1','T2','change']:
            self.assertAlmostEqual(r['interaction_'+k], -ref['selection_'+k])
            self.assertAlmostEqual(r['selection_'+k]-r['selection_tissue_'+k], r['interaction_'+k])
            self.assertAlmostEqual(r['total_'+k], r['selection_tissue_'+k]+r['scale_shift_all_'+k]+r['interaction_'+k])
            self.assertAlmostEqual(r['retained_scale_'+k]-r['all_tissue_'+k],r['total_'+k])
        self.assertAlmostEqual(r.interaction_change, r.interaction_T2-r.interaction_T1)
        self.assertTrue(np.isnan(ref.interaction_change))
    def test_hedges_g(self):
        y = self.run_audit()
        row = y[(y.rule==.2) & (y.scale=='Tissue')].iloc[0]
        a,b = np.array([2.1,3.,3.6]), np.array([2.9,3.1])
        pooled = np.sqrt((2*a.var(ddof=1)+b.var(ddof=1))/3)
        self.assertAlmostEqual(row.T1_g,(1-3/11)*(a.mean()-b.mean())/pooled)
    def test_all_reconstruction_missing(self):
        self.d['Reconstructed_DEMO'] = np.nan
        z = self.run_audit()
        self.assertTrue(z.loc[z.scale=='Reconstructed','change'].isna().all())
        self.assertTrue(z.loc[(z.rule=='All') & (z.scale=='Tissue'),'change'].notna().all())
    def test_malformed(self):
        self.d['score'] = self.d['score'].astype(object)
        self.d.loc[0,'score'] = 'malformed'
        with self.assertRaises(ValueError): self.run_audit()
    def test_threshold(self):
        y = self.run_audit()
        self.assertEqual(y.columns[:len(LEGACY)].tolist(), LEGACY)
        row = y[(y.rule==.2)&(y.scale=='Tissue')].iloc[0]
        self.assertEqual((row.entered_non,row.technical_fail_non,row.evaluable_non), (4,1,3))
        self.assertEqual((row.retained_pCR,row.excluded_pCR,row.excluded_non), (2,1,0))
        self.assertEqual((row.pass_T1_non,row.pass_T2_non,row.retained_non), (2,3,3))
        self.assertAlmostEqual(row.exclusion_difference,1/3)
        self.assertLess(row.lower,row.exclusion_difference)
        self.assertGreater(row.upper,row.exclusion_difference)
        self.assertAlmostEqual(row.T1,np.mean([2.1,3.,3.6])-np.mean([2.9,3.1]))
        self.assertAlmostEqual(row.T1_low,ttest_ind([2.1,3.,3.6],[2.9,3.1],equal_var=False).confidence_interval().low)
        self.assertAlmostEqual(row.change,row.T2-row.T1)
        self.assertAlmostEqual(row.selection_change,row.selection_T2-row.selection_T1)
        self.assertNotEqual(row.selection_T1,0)
        self.assertEqual(row.status,'ok')
        self.assertAlmostEqual(y[(y.rule==.2)&(y.scale=='Relative')].iloc[0].shift_T2,
                              -y[(y.rule==.2)&(y.scale=='Reference')].iloc[0].T2)
    def test_small(self):
        y = self.run_audit()
        row = y[y.rule==.3].iloc[0]
        self.assertEqual((row.retained_pCR,row.status),(1,'fewer_than_two'))
        self.assertTrue(np.isnan(row['T1']) and np.isnan(row['T2']) and np.isnan(row.change))
        self.assertTrue(np.isfinite(row.exclusion_difference))
        y = self.run_audit(self.d[self.d.non_pCR.eq(1)])
        self.assertTrue(y.T2.isna().all() and y.exclusion_difference.isna().all())
    def test_zero_variance(self):
        self.d['Tissue_DEMO']=2
        x = self.run_audit().iloc[0]
        self.assertTrue(np.isnan(x.T2_low))
        self.assertIn('zero_variance',x.status)
    def test_legacy_input(self):
        base=self.d[~self.d.case.eq('ex07')].drop(columns=['tech_ok','Reconstructed_DEMO'])
        x = self.run_audit(base)
        self.assertEqual(len(x),9)
        pd.testing.assert_frame_equal(x,self.run_audit(base.sample(frac=1,random_state=1)))
    def test_cutoffs(self):
        for cuts in [[np.inf],[np.nan],[.2,.2]]:
            with self.assertRaises(ValueError): audit(self.d,'DEMO',cuts)
    def test_write_once(self):
        with tempfile.TemporaryDirectory() as tmp:
            out=Path(tmp)/'x.tsv'
            cmd=[sys.executable,'-B',str(ROOT/'serial_audit.py'),str(ROOT/'synthetic.tsv'),'DEMO',str(out)]
            subprocess.run(cmd,cwd=tmp,check=True,capture_output=True)
            out.write_text('keep',encoding='utf-8')
            got=subprocess.run(cmd,cwd=tmp,capture_output=True)
            self.assertNotEqual(got.returncode,0)
            self.assertEqual(out.read_text(encoding='utf-8'),'keep')
    def test_exact_permutation_and_hodges_lehmann(self):
        # Build synthetic 10-pair cohort (7 non-pCR vs 3 pCR -> C(10,3)=120 >= 40 so exact 95% HL CI exists)
        rows = []
        for idx, (non_pcr, t1, t2, sc) in enumerate([
            (0, 4.0, 2.0, 0.15), (0, 4.2, 2.4, 0.25), (0, 3.8, 2.2, 0.30),
            (1, 4.1, 5.1, 0.45), (1, 4.3, 5.4, 0.50), (1, 3.9, 4.9, 0.55),
            (1, 4.5, 5.8, 0.60), (1, 4.0, 5.2, 0.62), (1, 4.4, 5.5, 0.70), (1, 4.2, 5.3, 0.75)
        ], 1):
            for visit, val in [('T1', t1), ('T2', t2)]:
                rows.append(dict(case=f's{idx:02d}', time=visit, non_pCR=non_pcr,
                                 score=0.5 if visit=='T1' else sc, epi=3.0, Tissue_DEMO=val, tech_ok=1))
        syn = pd.DataFrame(rows)
        res = audit(syn, 'DEMO', [0.2, 0.3], exact_permutation=True)
        r_all = res[(res.rule=='All') & (res.scale=='Tissue')].iloc[0]
        self.assertEqual(r_all.perm_mode, 'exact')
        # With unequal group sizes (7 vs 3) and extreme separation, only 1 of C(10,3)=120 splits achieves |diff| >= |obs|
        self.assertAlmostEqual(r_all.T2_perm_p, 1.0 / 120.0, places=10)
        p_t2 = np.array([5.1, 5.4, 4.9, 5.8, 5.2, 5.5, 5.3])
        q_t2 = np.array([2.0, 2.4, 2.2])
        pw = np.sort((p_t2[:, None] - q_t2[None, :]).ravel())
        self.assertAlmostEqual(r_all.T2_hl, float(np.median(pw)), places=10)
        self.assertLessEqual(r_all.T2_hl_low, r_all.T2_hl)
        self.assertGreaterEqual(r_all.T2_hl_high, r_all.T2_hl)
        self.assertTrue(np.isfinite(r_all.T2_hl_low) and np.isfinite(r_all.T2_hl_high))
        # Also test Monte Carlo fallback when max_exact is smaller than C(10,3)=120
        mc = audit(syn, 'DEMO', [0.2], exact_permutation=True, max_exact=50, n_permutations=1000, seed=7)
        self.assertEqual(mc.iloc[0].perm_mode, 'monte_carlo')
        # Verify CLI --exact-permutation
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)/'perm.tsv'
            cmd = [sys.executable, '-B', str(ROOT/'serial_audit.py'), str(ROOT/'synthetic.tsv'),
                   'DEMO', str(out), '--exact-permutation']
            subprocess.run(cmd, cwd=tmp, check=True, capture_output=True)
            df_cli = pd.read_csv(out, sep='\t')
            self.assertIn('T2_perm_p', df_cli.columns)
            self.assertIn('change_hl', df_cli.columns)


if __name__ == '__main__':
    unittest.main(verbosity=2)
