# SPDX-License-Identifier: MIT
"""Exploratory coverage study for two independent normal outcome groups."""
from argparse import ArgumentParser
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import nctdtr
from scipy.stats import t

SEED = 20261215
DRAWS = 50000


def interval_hits(t_obs, df, multiplier, target):
    # In the previous interval, c * ncp_low/high were the confidence limits.
    # The noncentral t CDF decreases with the noncentrality parameter.
    # With c=J*SE/S_pooled fixed in a sample, inclusion is equivalent to
    # .025 <= F(t_obs | df_W, ncp=target/c) <= .975.
    cdf = nctdtr(df, target / multiplier, t_obs)
    if not np.isfinite(cdf).all():
        raise ValueError('Non-finite noncentral t probability')
    return (cdf >= .025) & (cdf <= .975)


def scenario(n, m, s1, s0, delta, rng):
    # n and m denote the non-pCR and pCR group sizes respectively.
    sigma = np.sqrt((n*s1**2 + m*s0**2)/(n+m))
    sigma_df = np.sqrt(((n-1)*s1**2 + (m-1)*s0**2)/(n+m-2))
    mu = delta*sigma
    a = rng.normal(mu, s1, size=(DRAWS, n))
    b = rng.normal(0., s0, size=(DRAWS, m))
    d = a.mean(axis=1) - b.mean(axis=1)
    v1, v0 = a.var(axis=1, ddof=1), b.var(axis=1, ddof=1)
    u, v = v1/n, v0/m
    se = np.sqrt(u+v)
    df = (u+v)**2 / (u*u/(n-1) + v*v/(m-1))
    welch = abs(d-mu) <= t.ppf(.975, df)*se
    sp = np.sqrt(((n-1)*v1 + (m-1)*v0)/(n+m-2))
    c = (1-3/(4*(n+m-2)-1))*se/sp
    g = interval_hits(d/se, df, c, delta)
    alt = interval_hits(d/se, df, c, mu/sigma_df)
    if delta==0 and not np.array_equal(welch, g):
        raise ValueError('Null equivalence check')
    result = dict(n_non=n, n_pCR=m, sd_non=s1, sd_pCR=s0, target_smd=delta, target_difference=mu,
                  df_weighted_target_smd=mu/sigma_df, seed=SEED, draws=DRAWS)
    for name, hit in [('welch', welch), ('legacy_g', g), ('legacy_g_df_target', alt)]:
        coverage = hit.mean()
        result[name+'_hits'] = hit.sum()
        result[name+'_coverage'] = coverage
        result[name+'_mcse'] = np.sqrt(coverage*(1-coverage)/DRAWS)
    return result


def simulate():
    rng = np.random.default_rng(SEED)
    rows = []
    for (n,m), (s1,s0), delta in product([(16,5), (14,3)], [(1,1), (1,2), (2,1)], [0.,.8]):
        rows.append(scenario(n,m,s1,s0,delta,rng))
    return pd.DataFrame(rows)


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='New tab-separated file')
    args = parser.parse_args()
    results = simulate()
    results.to_csv(args.output, sep='\t', index=False, mode='x', float_format='%.12g')
    print(results[['n_non','n_pCR','sd_non','sd_pCR','target_smd','welch_coverage','legacy_g_coverage',
                   'legacy_g_df_target_coverage']].to_string(index=False))
