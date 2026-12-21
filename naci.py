# SPDX-License-Identifier: MIT
"""NACI audit from fixed, independently obtained expression and composition estimates."""
import argparse
import itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t
from statsmodels.stats.multitest import multipletests
from statsmodels.stats.proportion import confint_proportions_2indep
from threadpoolctl import threadpool_limits
import solver
from serial_audit.legacy import _robust_perm_hl

PANEL = 'CALR CD24 TAPBP CLDN4 PRDX4 IDO1 DST PSMB8 PSMB10 EFEMP1 FOSB A2ML1 IRF1 CEACAM6 ALDH1A3'.split()
EPI = 'EPCAM CDH1 KRT18 KRT19 DSG3 DSC2 SERPINB5 CLDN7 PKP3'.split()
EPI4 = 'EPCAM KRT8 KRT18 KRT19'.split()
CAF = 'COL1A1 DCN LUM FAP'.split()
FOCAL = ['CEACAM6', 'ALDH1A3']
TRANSFER = ['MKI67', 'IRF1']
TIMES = ['T1', 'T2', 'Change']
SEED, B = 20261213, 10000


def require(ok, description):
    if not ok:
        raise ValueError(description)


def read_inputs(base):
    """Use the linked visit keys. Reordering matrix columns cannot change the fit."""
    def read(filename, **kwargs):
        return pd.read_csv(base / filename, sep='\t', **kwargs)
    scores = read('scores.tsv', dtype={'id': str, 'case': str})
    meta = read('inputs/naci_meta.tsv', dtype={'id': str, 'case': str})
    for tab in [scores, meta]:
        require(len(tab) == 42 and tab.id.is_unique and tab.case.nunique() == 21 and
                tab[['id', 'case', 'time', 'non_pCR']].notna().all().all() and
                tab.time.isin(TIMES[:2]).all() and not tab.duplicated(['case', 'time']).any()
                and tab.non_pCR.isin([0, 1]).all() and (tab.groupby('case').non_pCR.nunique() == 1).all(),
                'Unresolved patient, visit or outcome key')
    paired = meta.sort_values(['time', 'case']).reset_index(drop=True)
    m = scores.set_index('id').loc[paired.id].reset_index()
    require(m[['case', 'time', 'non_pCR']].equals(paired[['case', 'time', 'non_pCR']]),
            'Score key does not agree with input metadata')
    np.testing.assert_allclose(m.project, paired.project, atol=1e-9, rtol=0)
    require(m[['project', 'IP_default', 'IP_unfiltered']].apply(lambda c: c.between(0, 1)).all().all()
            and m[['ok_default', 'ok_unfiltered']].eq(True).all().all(), 'Invalid score or reconstruction')
    require(m.non_pCR[:21].sum() == 16, 'Unexpected outcome totals')
    def matrix(filename):
        frame = read(filename, index_col=0)
        require(frame.index.is_unique and frame.columns.is_unique and set(frame.columns) == set(m.id)
                and np.isfinite(frame.values).all() and frame.values.min() >= 0, 'Invalid matrix inputs')
        return frame.loc[:, m.id]
    tissue = matrix('inputs/naci.tsv.gz')
    model = matrix('inputs/recon.tsv.gz')
    ip = matrix('Z_default.tsv.gz')
    ip_u = matrix('Z_unfiltered.tsv.gz')
    require([len(d) for d in (tissue, model, ip, ip_u)] == [17970, 17970, 17950, 17959]
            and set(ip.index) <= set(ip_u.index) <= set(tissue.index) == set(model.index)
            and set(PANEL + EPI + CAF + EPI4 + TRANSFER) <= set(ip.index), 'Gene set mismatch')
    np.testing.assert_allclose(model.sum(axis=0), 1e6, rtol=1e-7)
    for suffix, fitted in [('default', ip), ('unfiltered', ip_u)]:
        require(m['n_' + suffix].eq(len(fitted)).all(), 'Inconsistent retained gene count')
        np.testing.assert_allclose(m['mass_' + suffix], fitted.sum(axis=0), rtol=1e-7)
    matrices = dict(Tissue=tissue, Reconstructed=model, IP_default=ip, IP_unfiltered=ip_u)
    ref = read('inputs/ref.tsv.gz', index_col=0)
    require(ref.shape == (29184, 8) and ref.index.is_unique and ref.columns[0] == 'tumor_squamous'
            and np.isfinite(ref.values).all() and ref.values.min() >= 0, 'Incompatible reference')
    return m, matrices, ref


def scales(m, matrices, common):
    shared = matrices['IP_default'].index
    result = {}
    for scale, matrix in matrices.items():
        z = matrix.loc[shared] if common else matrix
        if common or scale != 'Tissue':
            require((z.sum(axis=0) > 1e-8).all(), 'Scale unavailable')
            z = 1e6 * z / z.sum(axis=0)
        x = np.log2(1 + z)
        for gene in PANEL + ['MKI67']:
            result[(gene, scale)] = x.loc[gene].to_numpy().reshape(2, -1)
        if scale == 'Tissue':
            proxy = {'Epi9': x.loc[EPI].mean(axis=0), 'CAF4': x.loc[CAF].mean(axis=0),
                     'score': m.project, **{k: x.loc[k] for k in EPI}}
            for key, v in proxy.items():
                result[(key, 'Reference')] = v.to_numpy().reshape(2, -1)
            for gene in PANEL + ['MKI67']:
                result[(gene, 'Epi9')] = result[(gene, scale)] - result[('Epi9', 'Reference')]
    return result


def visit_arrays(x):
    return zip(TIMES, (x[0], x[1], x[1] - x[0]))


def retention_rules(m, raw):
    ep = raw[('Epi9', 'Reference')]
    by = {'score': m.project.to_numpy().reshape(2, -1),
          'IP': m.IP_default.to_numpy().reshape(2, -1),
          'IP_unfiltered': m.IP_unfiltered.to_numpy().reshape(2, -1), 'epi': ep}
    rules = {'All': (None, None, np.ones(21, bool), np.ones(21, bool))}
    for method, x in by.items():
        if method != 'epi':
            for cutoff in [.10, .15, .20, .25, .30]:
                rules[f'{method}_{cutoff:.2f}'] = (method, cutoff, x[1] >= cutoff, x[0] >= cutoff)
        if method in ['epi', 'score']:
            for pct in [10, 20, 30]:
                n = int(np.floor(len(x[1]) * pct / 100 + 0.5))
                a, b = np.sort(x[1])[n-1:n+1]
                require(b > a, 'Tied boundary requires explicit handling')
                rules[f'{method}_low{pct}'] = (method, np.nan, x[1] >= b, None)
    for method, x in [('epi_low7pairs', ep[1]), ('epi_change_low7pairs', ep[1] - ep[0])]:
        a, b = np.sort(x)[6:8]
        require(b > a, 'Tied seven-pair exclusion boundary')
        rules[method] = (method, np.nan, x >= b, None)
    cutoff = 0.174622223966
    rules['mapped'] = ('score', cutoff, by['score'][1] >= cutoff, by['score'][0] >= cutoff)
    rules['epi_fall_1.5'] = ('epi_change', -1.5, ep[1] - ep[0] >= -1.5, None)
    return rules


def attrition(rules, non):
    rows = []
    for name, (score, cut, keep, pre) in rules.items():
        counts = {}
        for lab, group in [('non', non), ('pCR', ~non)]:
            counts['n_' + lab] = group.sum()
            counts['retained_' + lab] = (group & keep).sum()
            counts['excluded_' + lab] = (group & ~keep).sum()
            counts['pass_T1_' + lab] = np.nan if pre is None else (group & pre).sum()
        i, j = counts['excluded_pCR'], counts['excluded_non']
        ci = (np.nan, np.nan) if name == 'All' else confint_proportions_2indep(
            i, 5, j, 16, method='newcomb', compare='diff')
        rows.append(dict(rule=name, score=score, cutoff=cut, **counts, exclusion_difference=i/5 - j/16,
                         low=ci[0], high=ci[1], overlap_excluded_vs_score020=(~keep & ~rules['score_0.20'][2]).sum(),
                         discordant_vs_score020=(keep != rules['score_0.20'][2]).sum(),
                         estimable=min(5-i, 16-j) >= 2))
    return pd.DataFrame(rows)


def welch(x, non, mask):
    a, b = (x[arm & mask] for arm in [non, ~non])
    n, m = len(a), len(b)
    row = dict(n_non=n, n_pCR=m)
    if min(n, m) < 2:
        return dict(**row, status='fewer_than_two')
    va, vb = a.var(ddof=1), b.var(ddof=1)
    d = a.mean() - b.mean()
    row.update(mean_non=a.mean(), mean_pCR=b.mean(), sd_non=np.sqrt(va), sd_pCR=np.sqrt(vb), difference=d)
    u, v = va/n, vb/m
    if u + v <= 0:
        return dict(**row, status='zero_variance')
    df = (u + v)**2 / (u*u/(n-1) + v*v/(m-1))
    delta = t.ppf(.975, df) * np.sqrt(u + v)
    p = 2 * t.sf(abs(d)/np.sqrt(u + v), df)
    pooled = np.sqrt(((n - 1) * va + (m - 1) * vb) / (n+m-2))
    g = (1 - 3/(4 * (n+m-2) - 1)) * d / pooled if pooled > 1e-10 else np.nan
    return dict(**row, low=d-delta, high=d+delta, welch_df=df, g=g, p=p,
                status='sparse_descriptive' if min(n, m) < 4 else 'ok')


def comparisons(profiles, rules, non):
    rows = []
    for universe, data in profiles.items():
        for rule, (_, _, keep, _) in rules.items():
            for (gene, scale), values in data.items():
                if rule != 'All' and gene not in FOCAL + TRANSFER + ['Epi9']:
                    continue
                family = 'none'
                if rule == 'All':
                    family = 'proxy12' if scale == 'Reference' else ('panel15' if gene in PANEL else 'none')
                for time, vec in visit_arrays(values):
                    est = welch(vec, non, keep)
                    if rule != 'All' or family == 'none':
                        est.pop('p', None)
                    rows.append(dict(universe=universe, rule=rule, gene=gene, scale=scale, time=time,
                                     family=family, **est))
    out = pd.DataFrame(rows)
    for key, chunk in out.loc[out.family != 'none'].groupby(['universe', 'scale', 'time', 'family']):
        require(len(chunk) == (12 if key[-1] == 'proxy12' else 15), 'Incorrect correction family')
        out.loc[chunk.index, 'q_p'] = multipletests(chunk.p, method='fdr_bh')[1]
    return out


def boot(non):
    rng = np.random.default_rng(SEED)
    draw = []
    for group in [non, ~non]:
        ix = np.flatnonzero(group)
        sel = rng.choice(ix, size=(B, len(ix)))
        counts = np.zeros((B, len(non)), dtype=float)
        np.add.at(counts, (np.arange(B)[:, None], sel), 1.)
        draw.append(counts)
    return draw


def crossed(profiles, rules, non, weights, epi4=False):
    rows = []
    for name, (_, _, keep, _) in rules.items():
        if name == 'All':
            continue
        n, m = (int((group & keep).sum()) for group in [non, ~non])
        if min(n, m) < 2:
            continue
        w = [arr * keep for arr in weights]
        valid = np.minimum(w[0].sum(axis=1), w[1].sum(axis=1)) >= 2
        unique = np.minimum((w[0] > 0).sum(axis=1), (w[1] > 0).sum(axis=1)) >= 2
        require(np.all(valid >= unique), 'Distinct-patient criterion must be nested')
        def W(x, y):
            return x/np.maximum(x.sum(axis=1, keepdims=True), 1) - y/np.maximum(y.sum(axis=1, keepdims=True), 1)
        wa, wr = W(*weights), W(*w)
        pa, pr = W(non[None,:], (~non)[None,:]), W((non & keep)[None,:], ((~non) & keep)[None,:])
        A, R = np.vstack([pa, wa]), np.vstack([pr, wr])
        for universe, data in profiles.items():
            for gene in (TRANSFER if epi4 else FOCAL + TRANSFER):
                tissue = data[(gene, 'Tissue')]
                for scale in (['Epi4'] if epi4 else ['Epi9', 'Reconstructed', 'IP_default']):
                    if scale not in ['Epi9', 'Epi4'] and (name not in ['score_0.10', 'IP_0.10'] or gene not in FOCAL):
                        continue
                    x = data[(gene, scale)]
                    def components(Z):
                        return np.array([Z[0], Z[1], Z[1]-Z[0]]).T
                    a, r = A @ components(tissue), R @ components(tissue)
                    s, t2 = A @ components(x), R @ components(x)
                    z = dict(all_tissue=a, all_scaled=s, retained_tissue=r, retained_scaled=t2, all_scale=s-a,
                             retained_scale=t2-r, selection_tissue=r-a, selection_scaled=t2-s,
                             interaction=(t2-s)-(r-a), total=t2-a)
                    np.testing.assert_allclose(z['total'], z['all_scale'] + z['selection_tissue'] + z['interaction'], atol=1e-10)
                    if scale in ['Epi9', 'Epi4']:
                        np.testing.assert_allclose(z['interaction'], -(R-A) @ components(data[(scale,'Reference')]), atol=1e-10)
                    for term, v in z.items():
                        np.testing.assert_allclose(v[:,2], v[:,1]-v[:,0], atol=1e-10)
                        def bounds(mask):
                            return np.quantile(v[1:][mask], [.025, .975], axis=0)
                        lo, hi = bounds(valid)
                        ls, hs = bounds(unique)
                        for j, time in enumerate(TIMES):
                            stats = {}
                            if epi4 and term in ['all_tissue', 'all_scaled', 'retained_tissue', 'retained_scaled']:
                                mask = keep if term.startswith('retained') else np.ones_like(keep)
                                vec = components(tissue if term.endswith('tissue') else x)[:,j]
                                stats = {'cell_'+k: val for k,val in welch(vec, non, mask).items() if k != 'p'}
                            rows.append(dict(universe=universe, rule=name, gene=gene, scale=scale, time=time, term=term,
                                n_non=n, n_pCR=m, contrast=v[0,j], conditional_low=lo[j], conditional_high=hi[j],
                                usable=valid.sum(), distinct_low=ls[j], distinct_high=hs[j], distinct_usable=unique.sum(), draws=B,
                                **stats))
    return pd.DataFrame(rows)


def change_g(x, weights):
    a, b = weights
    def stats(arr):
        n = arr.sum(axis=1)
        avg = arr @ x/n
        return n, avg, arr @ (x*x) - n*avg**2
    n, ma, va = stats(a)
    m, mb, vb = stats(b)
    pooled = np.sqrt(np.maximum((va+vb)/(n+m-2), 0))
    return (1 - 3/(4 * (n+m-2) - 1)) * (ma-mb) / np.where(pooled > 1e-10, pooled, np.nan)


def shifts(profiles, weights, non):
    rows = []
    for universe, data in profiles.items():
        for gene in PANEL:
            for scale, ref in [('Epi9', 'Tissue'), ('Reconstructed', 'Tissue'), ('IP_default','Tissue'),
                               ('IP_default','Reconstructed')]:
                for (time, x), (_, y) in zip(visit_arrays(data[(gene,scale)]), visit_arrays(data[(gene,ref)])):
                    keep = np.ones_like(non)
                    d = welch(x-y, non, keep)
                    dg = welch(x, non, keep)['g'] - welch(y,non,keep)['g']
                    if time == 'T2' and gene in FOCAL:
                        draws = change_g(x, weights) - change_g(y, weights)
                        lo, hi = np.nanquantile(draws, [.025,.975])
                        valid = int(np.isfinite(draws).sum())
                    else:
                        valid, lo, hi = 0, np.nan, np.nan
                    rows.append(dict(universe=universe, gene=gene, time=time, scale=scale, comparator=ref,
                                     delta_log_contrast=d['difference'], low=d['low'], high=d['high'],
                                     delta_g=dg, dg_low=lo, dg_high=hi, valid=valid,
                                     p=d['p'] if ref == 'Reconstructed' else np.nan))
    out = pd.DataFrame(rows)
    for key, chunk in out.loc[out.comparator == 'Reconstructed'].groupby(['universe','time']):
        require(len(chunk) == 15, 'Unexpected family size')
        out.loc[chunk.index, 'q_p'] = multipletests(chunk.p, method='fdr_bh')[1]
    return out


def permutation(profiles, rules, non):
    import math
    out = []
    for universe, data in profiles.items():
        for rule in ['All', 'score_0.10']:
            keep = rules[rule][2]
            n, m = int((non & keep).sum()), int(((~non) & keep).sum())
            for (gene, scale), values in data.items():
                if gene not in FOCAL + ['Epi9'] or scale == 'IP_unfiltered':
                    continue
                for time, x in visit_arrays(values):
                    pm, p, hl, l, h = _robust_perm_hl(pd.Series(x), keep, non)
                    out.append(dict(universe=universe, rule=rule, gene=gene, scale=scale, time=time,
                                    n_non=n, n_pCR=m, allocations=math.comb(n+m,m), mode=pm,
                                    permutation_p=p, hl=hl, hl_low=l, hl_high=h))
    return pd.DataFrame(out)


def refit(m, matrices, ref):
    """Confirm the keyed eight-lineage reconstruction and perturbation grid from fixed inputs."""
    spec = solver.setup(matrices['Tissue'], ref)
    fit = solver.model(spec)
    np.testing.assert_allclose(fit['F'][0], m.project, atol=1e-8, rtol=0)
    frozen = matrices['Reconstructed'].loc[spec['genes']].values
    np.testing.assert_allclose(solver.recon(fit), np.log2(1 + frozen), atol=1e-7, rtol=0)
    sel = pd.Index(spec['genes']).get_indexer(PANEL)
    require((sel >= 0).all(), 'Missing grid gene')
    non = m.non_pCR.to_numpy()[21:] == 1
    def diff(mat):
        return mat[:,non].mean(axis=1) - mat[:,~non].mean(axis=1)
    tissue = diff(np.log2(1+matrices['Tissue'].loc[PANEL].values[:,21:]))
    shared = matrices['IP_default'].index
    den = matrices['Tissue'].loc[shared].values[:,21:].sum(axis=0)
    ctissue = diff(np.log2(1+1e6*matrices['Tissue'].loc[PANEL].values[:,21:]/den))
    pos = pd.Index(spec['genes']).get_indexer(shared)
    require((pos >= 0).all(), 'Missing shared gene')
    rows = []
    for fb,prior,fd,tau in itertools.product([.015,.03,.045], [.01,.05,.10], [.05,.10,.15], [.075,.15,.225]):
        z = solver.recon(fit, fb=fb,prior=prior,fd=fd,tau=tau)[:,21:]
        raw = diff(z[sel])
        common = diff(np.log2(1+1e6*np.expm1(z[sel]*np.log(2))/np.expm1(z[pos]*np.log(2)).sum(axis=0)))
        for universe, dx, base in [('native',raw,tissue),('common',common,ctissue)]:
            rows.append(dict(universe=universe, floor_B=fb, prior_A=prior, floor_D=fd, half_sat=tau,
                     CEACAM6_T2_diff=dx[-2], ALDH1A3_T2_diff=dx[-1],
                     n_T2_sign_reversals_of_15=(np.sign(dx) != np.sign(base)).sum(),
                     reversed_genes='|'.join(np.array(PANEL)[np.sign(dx) != np.sign(base)])))
    return pd.DataFrame(rows)


def run(base, out):
    m, matrices, ref = read_inputs(base)
    profiles = {key: scales(m, matrices, key == 'common') for key in ['native','common']}
    non = m.non_pCR.to_numpy()[:21] == 1
    rules = retention_rules(m, profiles['native'])
    draws = boot(non)
    out.mkdir(parents=True, exist_ok=True)
    def save(name, frame):
        frame.to_csv(out / (name+'.tsv'), sep='\t', index=False, float_format='%.12g', na_rep='NA')
        print(name, len(frame), flush=True)
    save('retention', attrition(rules, non))
    df = comparisons(profiles, rules, non)
    save('contrasts', df)
    save('table2', df.loc[(df.rule == 'All') & (df.time == 'T2') & df.gene.isin(FOCAL+['Epi9'])
                          & (df.scale != 'IP_unfiltered')])
    save('transfers', df.loc[(df.universe == 'native') & (df.rule.str.contains('_low[123]0$') | (df.rule == 'All'))
                             & df.gene.isin(TRANSFER+['Epi9']) & df.scale.isin(['Tissue','Epi9','Reference'])])
    save('crossed', crossed(profiles, rules, non, draws))
    x = np.log2(1 + matrices['Tissue'].loc[EPI4]).mean(axis=0).to_numpy().reshape(2,-1)
    xfer = {('Epi4', 'Reference'): x}
    for gene in TRANSFER:
        y = profiles['native'][(gene,'Tissue')]
        xfer[(gene,'Tissue')] = y
        xfer[(gene,'Epi4')] = y-x
    cut = {k:v for k,v in rules.items() if k.startswith('score_low')}
    save('epi4', crossed({'native':xfer}, cut, non, draws, epi4=True))
    save('shifts', shifts(profiles, draws, non))
    save('permutation', permutation(profiles, rules, non))
    save('grid', refit(m, matrices, ref))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path, help='Fixed input directory with scores.tsv and expression matrices')
    parser.add_argument('output', type=Path, help='New directory for aggregate TSV results')
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        parser.error('Use a new or empty output directory.')
    with threadpool_limits(limits=1):
        run(args.inputs, args.output)
