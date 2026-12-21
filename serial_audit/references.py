"""Conditional random-deletion references for a fixed matrix and measured pairs."""
from math import sqrt
from numbers import Integral

import numpy as np
from scipy.stats import hypergeom

from .records import binary, check_alignment


def reference_from_moments(n_low, n_high, kept_low, kept_high,
                           mean_var_low, mean_var_high, rms):
    """Use full-set mean sample variances and observed contrast displacement.

    The second reference conditions only on total retained and at least two
    retained in each group. It averages squared references before taking a root.
    """
    counts = [n_low, n_high, kept_low, kept_high]
    if not all(isinstance(c, Integral) and not isinstance(c, bool) for c in counts):
        raise ValueError("Integer group counts required.")
    nl, nh, ml, mh = map(int, counts)
    if not (2 <= ml <= nl and 2 <= mh <= nh):
        raise ValueError("Each group needs at least two retained and valid totals.")
    vl, vh, rms = map(float, (mean_var_low, mean_var_high, rms))
    if min(vl, vh, rms) < 0 or not np.isfinite((vl, vh, rms)).all():
        raise ValueError("Finite nonnegative variances and displacement required.")

    def variance(low, high):
        return (1 / low - 1 / nl) * vl + (1 / high - 1 / nh) * vh

    total = ml + mh
    k = np.arange(max(2, total - nl), min(nh, total - 2) + 1)
    logp = hypergeom.logpmf(k, nl + nh, nh, total)
    p = np.exp(logp - logp.max())
    p /= p.sum()
    matched = sqrt(variance(ml, mh))
    unstratified = sqrt(p @ variance(total - k, k))
    if not np.isfinite([matched, unstratified]).all():
        raise ArithmeticError("Nonfinite reference. Check inputs and scale.")
    return dict(n_low=nl, n_high=nh, m_low=ml, m_high=mh,
                excess_loss_pp=100 * ((nh - mh) / nh - (nl - ml) / nl),
                mean_var_low=vl, mean_var_high=vh, rms=rms,
                R_matched=matched, ratio_matched=rms / matched if matched else np.nan,
                R_unstratified=unstratified,
                ratio_unstratified=rms / unstratified if unstratified else np.nan,
                attrition_inflation_R_over_Runstrat=matched / unstratified if unstratified else np.nan,
                min_kept_high=int(k[0]), max_kept_high=int(k[-1]))


def pooled_vs_matched_reference(changes, high_response, retained_mask):
    """Both exact references and displacement for an aligned pairs-by-features matrix."""
    check_alignment(changes, high_response, retained_mask)
    y = np.asarray(changes, dtype=float)
    h = binary(high_response)
    keep = binary(retained_mask)
    if (y.ndim != 2 or not y.shape[1] or not np.isfinite(y).all()
            or len(h) != len(y) or keep.shape != h.shape):
        raise ValueError("Require a finite aligned matrix and two binary vectors.")
    ml, mh = int((keep & ~h).sum()), int((keep & h).sum())
    if min(ml, mh) < 2:
        raise ValueError("Each group needs at least two retained.")
    # Subtract one row in each group to remove constants before summation.
    centered = y.copy()
    for group in (~h, h):
        centered[group] -= y[group][0]
    delta = ((centered[keep & ~h].mean(0) - centered[keep & h].mean(0))
             - (centered[~h].mean(0) - centered[h].mean(0)))
    return reference_from_moments(int((~h).sum()), int(h.sum()), ml, mh,
                                  centered[~h].var(0, ddof=1).mean(),
                                  centered[h].var(0, ddof=1).mean(),
                                  np.sqrt(np.mean(delta ** 2)))
