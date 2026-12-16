"""Check the optimal nested sum against all permutations. Uses local files only."""
import argparse
import itertools
import math
from pathlib import Path
import numpy as np
import pandas as pd
from records import Audit
from schedule import steps, scores


def verify(values):
    k = len(values).bit_length()-1
    rows, order = steps(values)
    table = pd.DataFrame(rows)
    assert sorted(order) == list(range(k))
    def direct(candidate):
        return [values[sum(2**j for j in candidate[:i])] for i in range(k+1)]
    path = direct(order)
    assert path == table.optimal_schedule.tolist()
    sums = np.array([direct(x) for x in itertools.permutations(range(k))])
    assert sums.shape == (math.factorial(k), k+1)
    assert sum(path) == sums.sum(1).max()
    assert sum(path) >= table.greedy.sum()
    assert np.array_equal(table.independent_best, sums.max(0))
    np.testing.assert_allclose(table.expected_uniform, sums.mean(0))
    assert np.array_equal(table.lost_at_budget, sums.max(0)-path)
    return table


def synthetic():
    seed = 580925
    rng = np.random.default_rng(seed)
    cases = 0
    for k in range(8):
        for i in range(12):
            gains = rng.integers(0, 50, size=2**k)
            for s in range(1, 2**k):
                gains[s] += max(gains[s ^ (1 << j)] for j in range(k) if s & (1 << j))
            verify(gains.tolist())
            cases += 1
    # A best singleton with poor continuation. Choosing another first is optimal.
    example = verify([0, 7, 6, 7, 6, 7, 10, 10])
    assert example.lost_at_budget.sum() == 1
    assert example.greedy.sum() < example.optimal_schedule.sum()
    print('Checked', cases+1, 'synthetic objectives by permutation, seed', seed)
    x = pd.read_table(Path(__file__).with_name('schedule_example.tsv'))
    observed = verify(scores(Audit(x.iloc[:, 3:], x.high, x.failed, x.stratum)))
    assert observed.optimal_schedule.sum() == 35
    assert observed.greedy.sum() == 33
    assert observed.independent_best.sum() == 36
    print('Checked the synthetic expression example against all 24 orderings')

if __name__=="__main__":
    synthetic()
