"""Brute-force checks for blind.py."""
import argparse
import csv
import gzip
import hashlib
import itertools as it
from pathlib import Path

import numpy as np
import pandas as pd
from blind import HEADER, evaluate, read_pairs

HERE = Path(__file__).resolve().parent
SEED = 580913


def test_synthetic():
    x = read_pairs(HERE/'blind_example.tsv')
    predicted, summary = evaluate(x)
    assert summary['feasible_lists'] == 4
    assert predicted.guaranteed.tolist() == ['positive', 'unresolved', 'negative']
    invalid = 0
    for col, row, item in [('high', 2, '2'), ('stratum', 0, ' '), ('status', 1, 'lost'),
                           ('status', 3, 'failed'), ('excluded_total', 0, '1'),
                           ('excluded_total', 0, '0.25'), ('marker_A', 1, 'nan'),
                           ('marker_A', 3, 'inf')]:
        t = x.copy()
        t.loc[row, col] = item
        try:
            evaluate(t)
        except ValueError:
            invalid += 1
        else:
            raise AssertionError('accepted an invalid input')
    for t in [x[x.high == '1'], x.iloc[:, :4], x.rename(columns={'marker_A': 'marker_B'})]:
        try:
            evaluate(t)
        except ValueError:
            invalid += 1
        else:
            raise AssertionError('accepted an invalid matrix')
    rng = np.random.default_rng(SEED)
    compared = lists = 0
    for i in range(180):
        n = int(rng.integers(5, 11))
        h = np.arange(n) >= rng.integers(2, n - 1)
        s = rng.integers(1 + i % 3, size=n).astype(str)
        f = np.zeros(n, bool)
        for group in [h, ~h]:
            ids = np.flatnonzero(group)
            f[rng.choice(ids, int(rng.integers(len(ids)-1)), replace=False)] = True
        totals = [int(f[(s == a) & (h == b)].sum()) for a, b in zip(s, h)]
        state = np.where(rng.random(n) > (i % 5) / 4, 'unknown', np.where(f, 'failed', 'kept'))
        vals = rng.integers(-8, 9, size=(n, 9)) / 4
        vals[:, 0] = 0
        vals[:, 1] = h * .25
        x = pd.DataFrame(dict(high=h.astype(int), status=state, stratum=s, excluded_total=totals))
        x = pd.concat([x, pd.DataFrame(vals)], axis=1)
        possible = np.array(list(it.product([False, True], repeat=n)))
        possible = possible[(~possible[:, state == 'kept']).all(1) &
                            possible[:, state == 'failed'].all(1)]
        for j in range(n):
            mask = (s == s[j]) & (h == h[j])
            possible = possible[possible[:, mask].sum(1) == totals[j]]
        assert len(possible) >= 1
        lists += len(possible)
        exact = np.array([vals[~p & ~h].mean(0) - vals[~p & h].mean(0) for p in possible])
        for tau in [0., .25, .5, 3.]:
            out, summary = evaluate(x, tau)
            assert summary['feasible_lists'] == len(possible)
            np.testing.assert_allclose(out.lower, exact.min(0), atol=1e-11, rtol=0)
            np.testing.assert_allclose(out.upper, exact.max(0), atol=1e-11, rtol=0)
            status = np.where(((exact > 1e-10) & (exact >= tau - 1e-10)).all(0), 'positive',
                     np.where(((exact < -1e-10) & (exact <= -tau + 1e-10)).all(0),
                              'negative', 'unresolved'))
            can_pass = ((np.abs(exact) > 1e-10) & (np.abs(exact) >= tau - 1e-10)).any(0)
            status = np.where(can_pass, status, 'always_below')
            np.testing.assert_array_equal(status, out.guaranteed)
            assert summary['always_below'] == int((~can_pass).sum())
            assert summary['unresolved'] == int((status == 'unresolved').sum())
            assert summary['certified'] + summary['no_certificate'] == exact.shape[1]
            assert summary['no_certificate'] == summary['always_below'] + summary['unresolved']
            compared += exact.shape[1]
    print('Synthetic checks passed:', compared, 'feature/threshold cases,', lists,
          'lists,', invalid, 'invalid inputs, seed', SEED)

if __name__=="__main__":
    test_synthetic()
