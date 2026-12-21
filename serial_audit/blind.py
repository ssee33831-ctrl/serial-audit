"""Sharp mean-contrast limits without a complete exclusion list.

Use one row per patient and one signed or unsigned outcome per feature column.
The reported contrast is always group 0 minus group 1.
"""
import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd
from .records import checked_strata, TOL
from .matrix import read_tsv

HEADER = ['high', 'status', 'stratum', 'excluded_total']


def read_pairs(file):
    x = read_tsv(file)
    if list(x.columns[:4]) != HEADER or x.shape[1] < 5:
        raise ValueError("Expected high, status, stratum, excluded_total, then features.")
    return x


def evaluate(pairs, threshold=.25):
    """Use only known statuses and cell totals. No complete failed vector is needed."""
    x = pairs.reset_index(drop=True)
    if not np.isfinite(threshold) or threshold < 0:
        raise ValueError('threshold must be nonnegative and finite')
    if (not len(x) or x.shape[1] < 5 or list(x.columns[:4]) != HEADER
            or x.columns.has_duplicates):
        raise ValueError('invalid matrix or headers')
    status = x.status.to_numpy()
    if not x.status.isin(['kept', 'failed', 'unknown']).all():
        raise ValueError('each status must be kept, failed or unknown')
    checked_strata(x.stratum, len(x))
    high = pd.to_numeric(x.high, errors='raise').to_numpy()
    lost = pd.to_numeric(x.excluded_total, errors='raise').to_numpy(dtype=float)
    if (not np.isin(high, (0, 1)).all() or not np.isfinite(lost).all()
            or (lost < 0).any() or (lost != np.floor(lost)).any()):
        raise ValueError('high must be 0 or 1, excluded_total a non-negative integer')
    y = x.iloc[:, 4:].to_numpy(dtype=float)
    if not np.isfinite(y).all():
        raise ValueError('all feature values must be finite, including those in excluded pairs')
    cells = {}
    for i, key in enumerate(zip(high.astype(int), x.stratum)):
        cells.setdefault(key, []).append(i)
    n = [0, 0]
    lo = np.zeros((2, y.shape[1]))
    hi = np.zeros_like(lo)
    count = 1
    for (group, _), rows in cells.items():
        r = int(lost[rows[0]])
        if (lost[rows] != r).any() or r > len(rows):
            raise ValueError('one valid excluded_total per group and stratum is required')
        kept = status[rows] == 'kept'
        unknown = status[rows] == 'unknown'
        retain = len(rows) - r
        need = retain - int(kept.sum())
        nu = int(unknown.sum())
        if not 0 <= need <= nu:
            raise ValueError('verified statuses and cell totals are incompatible')
        count *= math.comb(nu, need)
        n[group] += retain
        known = y[rows][kept].sum(axis=0)
        candidates = np.sort(y[rows][unknown], axis=0)
        lo[group] += known + candidates[:need].sum(axis=0)
        hi[group] += known + candidates[nu-need:].sum(axis=0)
    if min(n) < 2:
        raise ValueError('fewer than two retained patients in a response group')
    lower = lo[0] / n[0] - hi[1] / n[1]
    upper = hi[0] / n[0] - lo[1] / n[1]
    if not np.isfinite([lower, upper]).all() or (lower > upper + TOL).any():
        raise ArithmeticError('numerical range exceeded, rescale inputs')
    positive = (lower > TOL) & (lower >= threshold - TOL)
    negative = (upper < -TOL) & (-upper >= threshold - TOL)
    # Each endpoint is attainable for this feature. A certificate needs
    # both a nonzero sign and the magnitude floor, including at floor zero.
    possible = ((upper > TOL) & (upper >= threshold - TOL)) | (
        (lower < -TOL) & (-lower >= threshold - TOL))
    certified = positive | negative
    below = ~possible & ~certified
    unresolved = ~certified & ~below
    direction = np.select([positive, negative, below],
                          ['positive', 'negative', 'always_below'], default='unresolved')
    features = pd.DataFrame(dict(feature=x.columns[4:], lower=lower, upper=upper,
                                 guaranteed=direction))
    summary = dict(pairs=len(x), retained_low=n[0], retained_high=n[1],
                   known_failed=int((status == 'failed').sum()),
                   known_kept=int((status == 'kept').sum()), feasible_lists=count,
                   threshold=threshold, features=y.shape[1],
                   guaranteed_positive=int(positive.sum()), guaranteed_negative=int(negative.sum()),
                   certified=int(certified.sum()), no_certificate=int((~certified).sum()),
                   always_below=int(below.sum()), unresolved=int(unresolved.sum()))
    return features, summary


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('pairs', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--threshold', type=float, default=.25)
    args = p.parse_args(argv)
    features, summary = evaluate(read_pairs(args.pairs), args.threshold)
    args.out.mkdir(parents=True, exist_ok=False)
    features.to_csv(args.out/'features.tsv', sep='\t', index=False, lineterminator='\n')
    pd.DataFrame([summary]).to_csv(args.out/'summary.tsv', sep='\t', index=False, lineterminator='\n')
    print(summary['feasible_lists'], 'feasible lists,',
          summary['certified'], 'features guaranteed at the specified threshold')


if __name__ == '__main__':
    main()
