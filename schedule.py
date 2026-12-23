"""Choose one nested order of verified exclusions for a known screening log."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from records import Audit, TOL


def scores(audit, threshold=.25, limit=4096):
    if 2**audit.k > limit:
        raise ValueError('shared search exceeds limit')
    target = audit.target(threshold)
    failures = np.flatnonzero(audit.f)
    values = []
    for subset in range(2**audit.k):
        verified = np.zeros_like(audit.f)
        verified[failures] = (subset & (1 << np.arange(audit.k))) != 0
        floor = audit._floor(verified, np.sign(audit.value))
        values.append(int((target & (floor > TOL) & (floor >= threshold - TOL)).sum()))
    return values


def steps(values):
    """Maximise the sum of coverage counts across all verification budgets."""
    total = len(values)
    k = total.bit_length() - 1
    if total != 2**k:
        raise ValueError('expected one coverage count per subset')
    accumulated = [0] * total
    previous = [0] * total
    accumulated[0] = values[0]
    for subset in range(1, total):
        candidates = [subset ^ (1 << j) for j in range(k) if subset & (1 << j)]
        previous[subset] = max(candidates, key=lambda x: accumulated[x])
        accumulated[subset] = accumulated[previous[subset]] + values[subset]
    path = [total - 1]
    for _ in range(k):
        path.append(previous[path[-1]])
    path.reverse()
    greedy = 0
    result = []
    order = []
    for size, subset in enumerate(path):
        if size:
            greedy = max((greedy | (1 << j) for j in range(k) if not greedy & (1 << j)),
                         key=lambda x: values[x])
            order.append((subset ^ path[size-1]).bit_length()-1)
        group = [s for s in range(total) if s.bit_count()==size]
        best = max(values[s] for s in group)
        result.append(dict(records=size, independent_best=best,
                           number_best=sum(values[s] == best for s in group),
                           optimal_schedule=values[subset], greedy=values[greedy],
                           expected_uniform=sum(values[s] for s in group)/len(group),
                           lost_at_budget=best-values[subset]))
    return result, order


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('pairs', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--threshold', type=float, default=.25)
    p.add_argument('--local-witness', action='store_true',
                   help='also save sensitive row indices locally')
    args = p.parse_args()
    from serial_audit.matrix import read_tsv
    x = read_tsv(args.pairs)
    if list(x.columns[:3]) != ['high','failed','stratum']:
        p.error('first columns must be high failed stratum')
    for col in ('high', 'failed'):
        x[col] = pd.to_numeric(x[col], errors='raise')
    a = Audit(x.iloc[:,3:], x.high, x.failed, x.stratum)
    summaries, order = steps(scores(a, args.threshold))
    table = pd.DataFrame(summaries)
    if args.local_witness:
        table['private_added_row_1_based'] = [''] + [str(np.flatnonzero(a.f)[idx]+1) for idx in order]
    args.out.mkdir(parents=True, exist_ok=False)
    table.to_csv(args.out/'schedule.tsv', sep='\t', index=False, lineterminator='\n')
    print('Gap between the sum of unconstrained optima and best nested sum:',
          int(table.lost_at_budget.sum()))


if __name__ == '__main__':
    main()
