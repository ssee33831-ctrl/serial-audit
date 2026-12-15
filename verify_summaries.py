# SPDX-License-Identifier: MIT
"""Verify the demonstration, release manifest and published NACI aggregate arithmetic."""
from pathlib import Path
import hashlib
from math import comb
import numpy as np
import pandas as pd
from scipy.stats import t as student_t
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
from serial_audit import audit

HERE = Path(__file__).resolve().parent


def require(check, message):
    if not check:
        raise ValueError(message)


def equal(a, b):
    np.testing.assert_allclose(a, b, rtol=1e-8, atol=2e-9, equal_nan=True)


def load(name):
    return pd.read_csv(HERE / name, sep='\t')


def contrasts(df):
    valid = df.loc[df.n_non.ge(2) & df.n_pCR.ge(2)]
    require(df.loc[~df.index.isin(valid.index), ['difference','g','low','high','mean_pCR','mean_non']].isna().all().all(),
            'Sparse contrast suppression')
    d = valid.mean_non - valid.mean_pCR
    equal(d, valid.difference)
    n, m = valid.n_non, valid.n_pCR
    a, b = valid.sd_non**2, valid.sd_pCR**2
    v = a/n + b/m
    df_w = v**2 / ((a/n)**2/(n-1) + (b/m)**2/(m-1))
    equal(valid.welch_df, df_w)
    width = student_t.ppf(.975, df_w)*np.sqrt(v)
    equal(valid.low, d-width)
    equal(valid.high, d+width)
    g = (1-3/(4*(n+m-2)-1))*d / np.sqrt(((n-1)*a + (m-1)*b)/(n+m-2))
    equal(valid.g, g)
    for key, chunk in valid.loc[valid.family.ne('none')].groupby(['universe','scale','time','family']):
        require(len(chunk) == (15 if key[-1]=='panel15' else 12), 'Unexpected BH family size')
        p = 2 * student_t.sf(abs(chunk.difference)/np.sqrt(v.loc[chunk.index]), df_w.loc[chunk.index])
        equal(chunk.p, p)
        equal(chunk.q_p, multipletests(p, method='fdr_bh')[1])


def crossed(df):
    keys = ['gene','universe','rule','scale','time']
    x = df.pivot(index=keys,columns='term',values='contrast')
    equal(x.retained_scaled - x.all_scaled, x.selection_scaled)
    equal(x.retained_tissue - x.all_tissue, x.selection_tissue)
    equal(x.all_scaled - x.all_tissue, x.all_scale)
    equal(x.retained_scaled - x.retained_tissue, x.retained_scale)
    equal(x.interaction, x.selection_scaled - x.selection_tissue)
    equal(x.interaction, x.retained_scale - x.all_scale)
    equal(x.total, x.all_scale + x.selection_tissue + x.interaction)
    equal(x.total, x.retained_scaled - x.all_tissue)
    y = df.pivot(index=keys[:-1]+['term'],columns='time',values='contrast')
    equal(y.Change, y.T2 - y.T1)
    require((df.distinct_usable <= df.usable).all() and (df.usable <= df.draws).all(), 'Bootstrap denominator')


def validate():
    test = load('synthetic.tsv')
    demo = audit(test, 'DEMO')
    demo['rule'] = demo.rule.astype(str)
    pd.testing.assert_frame_equal(demo, load('expected.tsv'), check_dtype=False, rtol=1e-9, atol=1e-9)
    if not (HERE/'results_index.tsv').exists():
        print('PASS. Synthetic example. No study aggregate manifest supplied.')
        return
    info = load('results_index.tsv')
    bundle = {}
    require(info.file.is_unique, 'Duplicate file in manifest')
    require(set(info.file) == {p.name for p in (HERE/'results').glob('*.tsv')}, 'Release manifest mismatch')
    for key in info.itertuples():
        rel = 'results/' + key.file
        require(hashlib.sha256((HERE/rel).read_bytes()).hexdigest() == key.sha256, 'Changed aggregate file '+key.file)
        frame = load(rel)
        require(frame.shape == (key.rows, key.columns), 'Incorrect dimensions in '+key.file)
        bundle[Path(key.file).stem] = frame
    contrasts(bundle['contrasts'])
    for name in ['table2','transfers']:
        columns = ['universe','rule','gene','scale','time']
        source = bundle['contrasts'].set_index(columns)
        subset = bundle[name].set_index(columns)
        pd.testing.assert_frame_equal(source.loc[subset.index], subset, check_dtype=False)
    sim = bundle['g_coverage']
    require(len(sim) == 12 and sim.draws.min() == 50000, 'Simulation design')
    for name in ['welch','legacy_g','legacy_g_df_target']:
        cov = sim[name+'_hits']/sim.draws
        equal(sim[name+'_coverage'], cov)
        equal(sim[name+'_mcse'], np.sqrt(cov*(1-cov)/sim.draws))
    zero = sim.loc[sim.target_smd==0]
    equal(zero.welch_hits, zero.legacy_g_hits)
    crossed(bundle['crossed'])
    crossed(bundle['epi4'])
    for r in bundle['retention'].itertuples():
        require(r.retained_pCR + r.excluded_pCR == r.n_pCR == 5 and r.retained_non + r.excluded_non == r.n_non == 16, 'Denominator')
        if r.rule != 'All':
            equal(r.exclusion_difference, r.excluded_pCR/5 - r.excluded_non/16)
            equal([r.low,r.high], confint_proportions_2indep(r.excluded_pCR,5,r.excluded_non,16,method='newcomb',compare='diff'))
    for r in bundle['permutation'].itertuples():
        require(r.allocations == comb(r.n_non+r.n_pCR,r.n_pCR), 'Label enumeration')
        equal(r.allocations*r.permutation_p, round(r.allocations*r.permutation_p))
    signs = bundle['contrasts'].query("time=='T2' and rule=='All' and family=='panel15'")
    for univ in ['native','common']:
        m = signs[signs.universe==univ].pivot(index='gene',columns='scale',values='difference')
        equal(np.sign(m.Reconstructed), np.sign(m.IP_default))
        require((np.sign(m.Reconstructed) != np.sign(m.Tissue)).sum()==(7 if univ=='native' else 6),'Sign count')
        grid = bundle['grid'].query('universe == @univ')
        require(len(grid) == 81 and not grid.duplicated(['floor_B','floor_D','prior_A','half_sat']).any(), 'Parameter grid')
    print(f'PASS. Synthetic example, {len(info)} aggregate files and selected arithmetic checks.')


if __name__ == '__main__':
    validate()
