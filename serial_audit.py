# SPDX-License-Identifier: MIT
"""Frequency and contrast audit of paired measurements. See README.md for conventions."""
import argparse
from itertools import combinations
from math import comb
from pathlib import Path
import warnings
import numpy as np
import pandas as pd
from scipy.stats import norm, t
from statsmodels.stats.proportion import confint_proportions_2indep
__version__ = '1.3.0'

LEGACY = ('marker rule scale retained_pCR retained_non exclusion_difference lower upper '
          'T1 T1_low T1_high T2 T2_low T2_high change change_low change_high shift_T2 shift_low shift_high').split()
DEFAULT = [.1, .15, .2, .25, .3]
LABELS = ('pCR', 'non')


def _check(d, marker, allow_incomplete):
    gene = 'Tissue_' + marker
    measures = ['score', 'epi', gene]
    extra = 'Reconstructed_' + marker
    if extra in d:
        measures.append(extra)
    required = ['case', 'time', 'non_pCR'] + measures
    if set(required) - set(d):
        raise ValueError('Expected columns: ' + ', '.join(required))
    if d.empty or d[['case', 'time', 'non_pCR']].isna().any().any():
        raise ValueError('Expected nonempty input with patient, visit and outcome.')
    d = d.copy()
    d['case'] = d['case'].astype(str).str.strip()
    if d['case'].eq('').any() or not d['time'].isin(['T1', 'T2']).all():
        raise ValueError('Use nonblank patient keys and T1 or T2.')
    if d.duplicated(['case', 'time']).any():
        raise ValueError('Duplicate patient/visit.')
    if 'tech_ok' not in d:
        d['tech_ok'] = 1
    for col in ['non_pCR', 'tech_ok']:
        d[col] = pd.to_numeric(d[col], errors='raise')
        if not d[col].isin([0, 1]).all():
            raise ValueError('Use 0 or 1 for ' + col)
    by = d.groupby('case', sort=True)
    if by.non_pCR.nunique().gt(1).any():
        raise ValueError('Inconsistent outcome across visits.')
    group = by.non_pCR.first()
    usable = d.tech_ok.eq(1)
    for col in measures:
        d[col] = pd.to_numeric(d[col], errors='raise')
    if np.isinf(d.loc[usable, measures].to_numpy(float)).any():
        raise ValueError('Infinite measurement in a visit marked usable.')
    if d.loc[usable, gene].isna().any():
        raise ValueError('Tissue abundance is required for a technically usable visit.')
    missing = by.size().ne(2)
    if missing.any() and not allow_incomplete:
        raise ValueError('Missing visit. Reconcile the record or use --allow-incomplete.')
    failed = (~missing) & by.tech_ok.min().eq(0)
    eligible = ~(missing | failed)
    flow = {}
    for category, lab in enumerate(LABELS):
        in_group = group.eq(category)
        flow['entered_' + lab] = int(in_group.sum())
        for key, mask in [('missing_pair', missing), ('technical_fail', failed), ('evaluable', eligible)]:
            flow[key + '_' + lab] = int((mask & in_group).sum())
    ids = group.index[eligible]
    a, b = [d[d.time.eq(visit)].set_index('case').loc[ids] for visit in ['T1', 'T2']]
    scales = {'Tissue': (a[gene], b[gene]), 'Relative': (a[gene] - a.epi, b[gene] - b.epi),
              'Reference': (a.epi, b.epi)}
    if extra in d:
        scales['Reconstructed'] = (a[extra], b[extra])
    return a, b, flow, scales


def _contrast(x, mask, non):
    """Non-pCR minus pCR group contrast and two-sided Welch interval."""
    p, q = [x[mask & arm].to_numpy(float) for arm in (non, ~non)]
    if min(len(p), len(q)) < 2:
        return [np.nan] * 3
    diff = float(p.mean() - q.mean())
    s, t2 = p.var(ddof=1)/len(p), q.var(ddof=1)/len(q)
    if s + t2 <= 0 or (np.ptp(p) == 0 and np.ptp(q) == 0):
        return [diff, np.nan, np.nan]
    df = (s + t2)**2 / (s*s/(len(p)-1) + t2*t2/(len(q)-1))
    delta = float(t.ppf(.975, df) * np.sqrt(s + t2))
    return [diff, diff-delta, diff+delta]


def _g(x, mask, non):
    a, b = [x[mask & arm].to_numpy(float) for arm in (non, ~non)]
    if min(len(a), len(b)) < 2:
        return np.nan
    df = len(a)+len(b)-2
    pooled = np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/df)
    if pooled <= 1e-10:
        return np.nan
    return (1-3/(4*df-1)) * (a.mean()-b.mean()) / pooled


def _mw_critical(n1, n2, alpha=0.05):
    """Exact critical rank count k (1-based index k+1) for two-sided (1-alpha) Hodges-Lehmann CI."""
    total = comb(n1 + n2, n1)
    if 2.0 / total > alpha:
        return None
    m = n1 * n2
    if n1 + n2 <= 300:
        dp = np.zeros((n2 + 1, m + 1), dtype=object)
        dp[:, 0] = 1
        for i in range(1, n1 + 1):
            nxt = np.zeros_like(dp)
            nxt[0, 0] = 1
            for j in range(1, n2 + 1):
                lim = i * j
                nxt[j, :lim + 1] = nxt[j - 1, :lim + 1]
                nxt[j, j:lim + 1] += dp[j, :lim + 1 - j]
            dp = nxt
        counts = dp[n2]
        cum = 0
        best = None
        for k in range(m // 2 + 1):
            cum += int(counts[k])
            if 2.0 * cum / total <= alpha:
                best = k
            else:
                break
        return best
    mu = 0.5 * m
    sigma = np.sqrt(n1 * n2 * (n1 + n2 + 1) / 12.0)
    k = int(np.floor(mu - norm.ppf(1.0 - 0.5 * alpha) * sigma - 0.5))
    return max(k, 0) if 0 <= k < m // 2 else None


def _robust_perm_hl(x, mask, non, max_exact=50000, n_permutations=20000, seed=20261213):
    """Exact/Monte Carlo two-sided permutation P value for mean difference and Hodges-Lehmann estimate + 95% CI."""
    p, q = [x[mask & arm].to_numpy(float) for arm in (non, ~non)]
    n1, n0 = len(p), len(q)
    if min(n1, n0) < 2:
        return 'fewer_than_two', np.nan, np.nan, np.nan, np.nan
    obs = abs(float(p.mean() - q.mean()))
    pooled = np.concatenate([p, q])
    n_tot = n1 + n0
    total_sum = float(pooled.sum())
    k = min(n1, n0)
    n_comb = comb(n_tot, k)
    if np.ptp(pooled) == 0:
        perm_mode, perm_p = ('exact' if n_comb <= max_exact else 'monte_carlo'), 1.0
    elif n_comb <= max_exact:
        idx = np.fromiter((i for c in combinations(range(n_tot), k) for i in c), dtype=int, count=n_comb * k).reshape(n_comb, k)
        sub_sums = pooled[idx].sum(axis=1)
        if k == n0:
            diffs = np.abs((total_sum - sub_sums) / n1 - sub_sums / n0)
        else:
            diffs = np.abs(sub_sums / n1 - (total_sum - sub_sums) / n0)
        perm_p = float(np.mean(diffs >= obs - 1e-12))
        perm_mode = 'exact'
    else:
        rng = np.random.default_rng(seed)
        exceed = 0
        for _ in range(n_permutations):
            perm = rng.permutation(pooled)
            d = abs(float(perm[:n1].mean() - perm[n1:].mean()))
            if d >= obs - 1e-12:
                exceed += 1
        perm_p = float((exceed + 1.0) / (n_permutations + 1.0))
        perm_mode = 'monte_carlo'
    diffs_pw = np.sort((p[:, None] - q[None, :]).ravel())
    hl = float(np.median(diffs_pw))
    crit = _mw_critical(n1, n0)
    if crit is None or np.ptp(pooled) == 0:
        hl_low, hl_high = (hl, hl) if (crit is not None and np.ptp(pooled) == 0) else (np.nan, np.nan)
    else:
        hl_low = float(diffs_pw[crit])
        hl_high = float(diffs_pw[len(diffs_pw) - 1 - crit])
    return perm_mode, perm_p, hl, hl_low, hl_high


def audit(d, marker, thresholds=DEFAULT, allow_incomplete=False, exact_permutation=False,
          max_exact=50000, n_permutations=20000, seed=20261213):
    cuts = [float(c) for c in thresholds]
    if len(cuts) != len(set(cuts)) or not np.isfinite(cuts).all():
        raise ValueError('Use finite, distinct thresholds.')
    if max_exact < 1 or n_permutations < 1:
        raise ValueError('Permutation limits must be positive integers.')
    a, b, flow, scales = _check(d, marker, allow_incomplete)
    non = a.non_pCR.eq(1)
    rows = []
    complete = pd.Series(True, index=a.index)
    tissue1, tissue2 = scales['Tissue']
    for cut in [None] + cuts:
        for scale, (x, y) in scales.items():
            observed = x.notna() & y.notna()
            base = observed & (complete if cut is None else b.score.notna())
            keep = base if cut is None else base & b.score.ge(cut)
            pre = base if cut is None else base & a.score.ge(cut)
            counts = dict(flow)
            for lab, group in zip(LABELS, [~non, non]):
                counts['missing_scale_'+lab] = int((~observed & group).sum())
                counts['missing_score_T2_'+lab] = int((observed & b.score.isna() & group).sum())
                counts['missing_score_T1_'+lab] = int((observed & a.score.isna() & group).sum())
                counts['eligible_'+lab] = int((base & group).sum())
                counts['excluded_'+lab] = int((base & ~keep & group).sum())
                counts['retained_'+lab] = counts['pass_T2_'+lab] = int((keep & group).sum())
                counts['pass_T1_'+lab] = int((pre & group).sum())
            i, j = counts['excluded_pCR'], counts['excluded_non']
            u, v = counts['eligible_pCR'], counts['eligible_non']
            ci = (np.nan, np.nan) if cut is None or min(u,v)==0 else confint_proportions_2indep(
                i, u, j, v, method='newcomb', compare='diff')
            rec = dict(marker=marker, rule='All' if cut is None else cut, scale=scale,
                       exclusion_difference=(i/u-j/v if min(u,v) else np.nan), lower=ci[0], upper=ci[1], **counts)
            shifts = {'T1':x, 'T2':y, 'change':y-x}
            if scale in ('Relative', 'Reconstructed'):
                shifts['shift_T2'] = y-scales['Tissue'][1]
            else:
                rec.update(shift_T2=np.nan, shift_low=np.nan, shift_high=np.nan)
            flags = []
            perm_modes = []
            for key, value in shifts.items():
                suffix = key if key != 'shift_T2' else 'shift'
                point, low, high = _contrast(value, keep, non)
                rec[key], rec[suffix + '_low'], rec[suffix + '_high'] = point, low, high
                if key in ('T1', 'T2', 'change'):
                    rec[key + '_g'] = _g(value, keep, non)
                if np.isfinite(point) and not np.isfinite(low):
                    flags.append(key)
                if exact_permutation and key in ('T1', 'T2', 'change'):
                    pmode, pp, hl, hll, hlh = _robust_perm_hl(
                        value, keep, non, max_exact=max_exact, n_permutations=n_permutations, seed=seed)
                    perm_modes.append(pmode)
                    rec[key + '_perm_p'] = pp
                    rec[key + '_hl'] = hl
                    rec[key + '_hl_low'] = hll
                    rec[key + '_hl_high'] = hlh
            if exact_permutation:
                rec['perm_mode'] = perm_modes[0] if perm_modes else 'fewer_than_two'
            for key, whole in [('T1', tissue1), ('T2', tissue2), ('change', tissue2 - tissue1)]:
                # Compute all four cells on the same two sets for this scale and rule.
                at = _contrast(whole, base, non)[0]
                rt = _contrast(whole, keep, non)[0]
                ax = _contrast(shifts[key], base, non)[0]
                rx = rec[key]
                rec['all_tissue_'+key], rec['retained_tissue_'+key] = at, rt
                rec['all_scale_'+key], rec['retained_scale_'+key] = ax, rx
                rec['selection_'+key], rec['selection_tissue_'+key] = rx-ax, rt-at
                if scale != 'Reference':
                    rec['scale_shift_all_'+key] = ax-at
                    rec['scale_shift_retained_'+key] = rx-rt
                    rec['interaction_'+key] = (rx-ax) - (rt-at)
                    rec['total_'+key] = rx-at
            if min(u-i, v-j) < 2:
                rec['status'] = 'fewer_than_two'
            elif flags:
                rec['status'] = 'zero_variance_' + '+'.join(flags)
            else:
                rec['status'] = 'ok'
            rows.append(rec)
    z = pd.DataFrame(rows)
    return z[LEGACY + [col for col in z if col not in LEGACY]]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--version', action='version', version=__version__)
    p.add_argument('table', type=Path)
    p.add_argument('marker')
    p.add_argument('out', type=Path)
    p.add_argument('--thresholds', type=float, nargs='+', default=DEFAULT)
    p.add_argument('--allow-incomplete', action='store_true', help='Report and omit missing pairs.')
    p.add_argument('--exact-permutation', action='store_true',
                   help='Add exact/Monte Carlo two-sided permutation P values and Hodges-Lehmann location shifts.')
    p.add_argument('--max-exact', type=int, default=50000,
                   help='Maximum combinations C(N, n1) for exact permutation enumeration (default: 50000).')
    p.add_argument('--n-permutations', type=int, default=20000,
                   help='Monte Carlo draws when C(N, n1) exceeds --max-exact (default: 20000).')
    p.add_argument('--seed', type=int, default=20261213, help='Random seed for Monte Carlo permutation fallback.')
    args = p.parse_args()
    try:
        data = pd.read_csv(args.table, sep='\t', dtype={'case':str})
        result = audit(data, args.marker, args.thresholds, args.allow_incomplete,
                       exact_permutation=args.exact_permutation, max_exact=args.max_exact,
                       n_permutations=args.n_permutations, seed=args.seed)
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore', 'invalid value encountered in cast', RuntimeWarning)
            result.to_csv(args.out, sep='\t', index=False, mode='x')
    except (ValueError, OSError) as exc:
        p.error(str(exc))
    print('Wrote',len(result),'rows of aggregate contrasts.')


if __name__ == '__main__':
    main()
