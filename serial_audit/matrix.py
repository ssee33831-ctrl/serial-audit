"""Two-visit matrix audit.
Local processing only. No disease, marker or cohort-specific defaults.
"""
import argparse
import csv
from decimal import Decimal, InvalidOperation, ROUND_HALF_UP, localcontext
from itertools import combinations, product
import math
from pathlib import Path
import numpy as np
import pandas as pd
from .references import reference_from_moments


EPS = np.finfo(float).eps


def check(ok, why):
    if not ok:
        raise ValueError(why)


def save(table, path):
    table.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.15g",
                 lineterminator="\n")


def read_tsv(path, *, keyed=False):
    """Parse once. A ragged record must never shift a patient key into the index."""
    with open(path, encoding="utf-8-sig", newline="") as fp:
        reader = csv.reader(fp, delimiter="\t", strict=True)
        head = next(reader, [])
        check(head and (not keyed or head[0] == "id") and len(set(head)) == len(head)
              and all(v.strip() for v in head), "Check the schema for unique, nonempty headers and the key.")
        rows = []
        for row in reader:
            check(len(row) == len(head),
                  f"Wrong field count at line {reader.line_num}. Expected {len(head)}, got {len(row)}.")
            check(row[0].strip() and row[0] == row[0].strip(),
                  f"Blank or padded key at line {reader.line_num}.")
            rows.append(row)
    return pd.DataFrame(rows, columns=head, dtype=str)


def keyed(path):
    data = read_tsv(path, keyed=True).set_index("id")
    check(data.index.is_unique, "Blank or duplicate ID.")
    return data


def numeric(table):
    return table.replace({"": np.nan, "NA": np.nan}).astype(float)


def prepare(meta, t1, t2, genes=None, refs=None, alt1=None, alt2=None):
    """Align by unique keys. Absence or an all-missing row indicates no visit."""
    check(set(("high", "score")) <= set(meta.columns), "Need high and score.")
    check((alt1 is None) == (alt2 is None) and not (refs and alt1 is not None),
          "Supply a reference list or both alternative matrices.")
    for z in (meta, t1, t2, alt1, alt2):
        if z is None:
            continue
        check(z.index.is_unique and z.columns.is_unique
              and not z.index.hasnans and all(str(v).strip() for v in z.index),
              "Blank or duplicate ID or duplicate feature.")
        check(z.index.isin(meta.index).all(), "Unknown key absent from metadata.")
    check(meta.high.astype(str).isin(["0", "1"]).all(), "high must be 0 or 1.")
    high = meta.high.astype(int).to_numpy(dtype=bool)
    score = numeric(meta.score).to_numpy(dtype=float)
    tie = numeric(meta.tie).to_numpy(dtype=float) if "tie" in meta else np.zeros(len(meta))
    refs = list(refs or [])
    if genes is None:
        genes = [v for v in t1 if v not in refs]
        check(set(t1) == set(t2), "Visit feature sets differ. Specify common targets.")
    genes = list(genes)
    cols = genes + refs
    check(genes and len(set(cols)) == len(cols), "Empty, repeated or overlapping targets/references.")

    def matrix(df, labels):
        check(set(labels).issubset(df.columns), "Required feature is missing.")
        x = numeric(df.loc[:, labels].reindex(meta.index)).to_numpy(dtype=float)
        check(np.all(np.isfinite(x).all(1) | np.isnan(x).all(1)),
              "Partial or infinite row. Resolve measurement QC before auditing.")
        return x

    X, Y = matrix(t1, genes), matrix(t2, genes)
    if alt1 is not None:
        U, V = matrix(alt1, genes), matrix(alt2, genes)
    elif refs:
        a, b = matrix(t1, refs), matrix(t2, refs)
        U, V = X - a.mean(1)[:, None], Y - b.mean(1)[:, None]
    else:
        U, V = X.copy(), Y.copy()
    whole = np.isfinite(X[:, 0]) & np.isfinite(Y[:, 0])
    common = whole & np.isfinite(U[:, 0]) & np.isfinite(V[:, 0])
    check(np.isfinite(score[whole]).all() and np.isfinite(tie[whole]).all(),
          "Missing score or tie for a complete whole-tissue pair.")
    return (genes, X, Y, U, V, high, score, tie, whole, common)


def rank_fraction(value):
    try:
        f = Decimal(str(value))
    except InvalidOperation as exc:
        raise ValueError("Expected a decimal rank fraction.") from exc
    check(f.is_finite() and 0 <= f <= 1, "Rank fraction outside [0,1].")
    return f


def choose(score, tie, keys, whole, *, fraction=.20, threshold=None,
           ties="error", drop="low"):
    check(drop in ("low", "high") and ties in ("secondary", "error"), "Invalid rule.")
    ix = np.flatnonzero(whole)
    check(threshold is None or np.isfinite(threshold), "Threshold must be finite.")
    if threshold is not None:
        return whole & ((score >= threshold) if drop == "low" else (score <= threshold)), 0, 0
    fraction = rank_fraction(fraction)
    sign = 1 if drop == "low" else -1
    secondary = tie if ties == "secondary" else np.zeros_like(tie)
    order = ix[np.lexsort((sign * secondary[ix], sign * score[ix]))]
    with localcontext() as ctx:
        ctx.prec = len(fraction.as_tuple().digits) + len(str(len(ix)))
        k = int((fraction * len(ix)).to_integral_value(rounding=ROUND_HALF_UP))
    keep = whole.copy()
    keep[order[:k]] = False
    count = dropped = 0
    if 0 < k < len(ix) and score[order[k-1]] == score[order[k]]:
        check(ties == "secondary" and tie[order[k-1]] != tie[order[k]],
              "Score tied at cutoff. Specify a resolving secondary score and --ties secondary.")
        boundary = whole & (score == score[order[k]])
        count, dropped = int(boundary.sum()), int((boundary & ~keep).sum())
    return keep, count, dropped


def weights(high, keep, seed, cap=100000, draws=10000):
    """Yield group-matched weight blocks. The same rows apply to every feature."""
    groups = []
    size = 1
    for label in (False, True):
        idx = np.flatnonzero(high == label)
        m = int(keep[idx].sum())
        check(m >= 2, "Fewer than two retained per group.")
        groups.append((idx, m))
        size *= math.comb(len(idx), m)
    exact = size <= cap
    reps = size if exact else draws
    check(reps >= 1, "Positive number of draws required.")
    if exact:
        # Store the smaller of the retained and deleted sets for each group.
        it = product(*(combinations(idx, min(m, len(idx)-m)) for idx, m in groups))
    rng = np.random.default_rng(seed)
    for start in range(0, reps, 1024):
        n = min(1024, reps - start)
        W = np.zeros((n, len(high)))
        sample = [next(it) for _ in range(n)] if exact else None
        for j, (idx, m) in enumerate(groups):
            d = min(m, len(idx)-m)
            if d == 0:
                continue
            if exact:
                selected = np.array([z[j] for z in sample])
            else:
                selected = idx[np.argsort(rng.random((n, len(idx))), axis=1)[:, :d]]
            s = 1 if j == 0 else -1
            W[:, idx] = s*((1/m if d != m else 0) - 1/len(idx))
            W[np.arange(n)[:, None], selected] += s*(1 if d == m else -1)/m
        yield W, exact, size


def retained_bounds(Y, high, keep):
    """Per-feature extremal retained L minus H contrasts at fixed stratum counts."""
    lower, upper = np.zeros(Y.shape[1]), np.zeros(Y.shape[1])
    for sign, group in [(1, ~high), (-1, high)]:
        m = (group & keep).sum()
        check(m >= 2, "Insufficient retained support for bounds.")
        z = np.sort(sign * Y[group], axis=0)
        lower += z[:m].mean(axis=0)
        upper += z[-m:].mean(axis=0)
    return lower, upper, (lower > 1e-10) | (upper < -1e-10)


def contrast(high, keep):
    return (~high & keep)/sum(~high & keep) - (high & keep)/sum(high & keep)


def reference(M, delta, high, keep, seed=552026, cap=100000, draws=10000,
              *, precision_inputs=()):
    """Analytic expected mean square and a matched deletion distribution."""
    g = M.shape[1]
    centered = M - M.mean(1)[:, None]
    dz = delta - delta.mean()
    R2 = np.zeros(2)
    kernel = []
    variances = np.zeros(2)
    for j, A in enumerate((M, centered)):
        Q = np.zeros_like(A, dtype=float)
        for group_ix, h in enumerate((~high, high)):
            n, m = h.sum(), (h & keep).sum()
            q = A[h]
            q = q - q[0]
            # Centre subtraction can leave a few ulps when all row profiles
            # differ only by additive offsets. Use the input units of this
            # group, before centring, and require every feature to agree.
            scale = np.abs(M[h]).max(axis=0)
            # A small difference can inherit rounding from much larger visits.
            for source in precision_inputs:
                scale = np.maximum(scale, np.abs(source[h]).max(axis=0))
            if j:
                scale = scale + scale.mean()
            if (np.abs(q) <= 8 * EPS * scale).all():
                continue
            s2 = q.var(0, ddof=1).mean()
            if not j:
                # A fully retained group still contributes to total-matched deletion.
                variances[group_ix] = s2
            if m == n:
                continue
            R2[j] += (1/m - 1/n) * s2
            Q[h] = q - q.mean(axis=0)
        kernel.append(Q @ Q.T / g)
    totals = []
    for W, exact, size in weights(high, keep, seed, cap, draws):
        totals.append(np.stack([np.maximum(0, ((W @ K) * W).sum(1)) for K in kernel], axis=1))
    dist2 = np.concatenate(totals)
    if exact:
        np.testing.assert_allclose(dist2.mean(0), R2, atol=0, rtol=1e-9)
    result = dict(draws=len(dist2), enumerated=exact, possible=str(size),
                  seed=None if exact else seed, mean_shift=delta.mean() if R2[0] else 0.)
    # The observed shift subtracts contrasts in the original input units.
    # Account for cancellation even when its RMS is small relative to M.
    input_scale = np.sqrt(np.mean(np.abs(M).mean(axis=0)**2))
    for j, (d, prefix) in enumerate(((delta, ""), (dz, "centered_"))):
        R = np.sqrt(R2[j])
        rms = np.sqrt(np.mean(d*d)) if R > 0 else 0.
        v = np.sqrt(dist2[:, j])
        tail_tol = EPS * (64 * max(R, rms) + 8 * input_scale)
        values = dict(rms=rms, R=R, ratio=rms/R if R > 0 else np.nan,
                      reason="ok" if R > 0 else "zero_reference",
                      upper=int(np.count_nonzero(v >= rms - tail_tol)),
                      p025=np.quantile(v, .025), median=np.median(v), p975=np.quantile(v, .975),
                      deletion_mean_square=dist2[:, j].mean())
        result.update({prefix+k: val for k, val in values.items()})
    # Use the same truncated hypergeometric distribution as the moment replay.
    dual = reference_from_moments(int((~high).sum()), int(high.sum()),
                                  int((~high & keep).sum()), int((high & keep).sum()),
                                  *variances, result["rms"])
    result.update(dual)
    result["R"] = dual["R_matched"]
    result["ratio"] = dual["ratio_matched"]
    return result


def audit(meta, t1, t2, *, genes=None, refs=None, alt1=None, alt2=None,
          fraction=.20, threshold=None, ties="error", drop="low",
          seed=552026, cap=100000, draws=10000):
    (genes, X, Y, U, V, high, score, tie, whole, common) = prepare(
        meta, t1, t2, genes, refs, alt1, alt2)
    keep, nboundary, dboundary = choose(score, tie, meta.index, whole,
            fraction=fraction, threshold=threshold, ties=ties, drop=drop)
    stages = [("registered", np.ones(len(meta), bool)),
              ("whole_T1", np.isfinite(X[:, 0])), ("whole_T2", np.isfinite(Y[:, 0])),
              ("whole_paired", whole), ("whole_retained", whole & keep),
              ("alternate_paired_and_whole", common), ("common_retained", common & keep)]
    flow = pd.DataFrame([dict(stage=name, low=int(sum(f & ~high)), high=int(sum(f & high)),
                             total=int(sum(f))) for name, f in stages])
    info = dict(genes=len(genes), boundary_tied=nboundary, boundary_dropped=dboundary,
                rule="rank" if threshold is None else "threshold",
                cutoff=fraction if threshold is None else threshold, ties=ties, drop=drop,
                alternative="offset" if refs else "matrix" if alt1 is not None else "identity")
    # Rank once in complete whole tissue. Technical loss cannot redefine the screen.
    detail, summaries = [], []
    for label, eligible in [("whole_max", whole), ("common", common)]:
        h, k = high[eligible], keep[eligible]
        if min(sum(h & k), sum(~h & k)) < 2:
            summaries.append(dict(**info, population=label, status="insufficient_retained"))
            continue
        A = contrast(h, np.ones(len(h), bool))
        C = contrast(h, k)
        m1, m2, l1, l2 = X[eligible], Y[eligible], U[eligible], V[eligible]
        matrices = [("T1", m1, l1), ("T2", m2, l2), ("paired", m2-m1, l2-l1)]
        for visit, M, L in matrices:
            a, c = A @ M, C @ M
            values = dict(feature=genes, population=label, visit=visit, A=a, C=c, selection=c-a)
            for scale, T, d in [("whole", M, c-a), ("alternate", L, (C-A) @ L)]:
                if scale == "alternate" and label == "whole_max":
                    continue
                lo, hi, stable = retained_bounds(T, h, k)
                values[scale+"_min"] = lo
                values[scale+"_max"] = hi
                values[scale+"_sign_invariant"] = stable
                observed = C @ T
                tol = 8 * len(T) * EPS * np.abs(T).max(axis=0)
                check(((observed >= lo-tol) & (observed <= hi+tol)).all(), "Bounds failure")
                if label == "common" and np.array_equal(common, whole) and scale == "whole":
                    existing = next(row for row in summaries if row["population"] == "whole_max"
                                    and row["visit"] == visit)
                    summaries.append(dict(existing, population=label))
                else:
                    sources = ()
                    if visit == "paired":
                        sources = (m1, m2) if scale == "whole" else (l1, l2)
                    if scale == "alternate" and refs:
                        sources += (m1, m2) if visit == "paired" else (M,)
                    summaries.append(dict(**info, population=label, visit=visit, scale=scale,
                                     status="ok", **reference(T, d, h, k, seed, cap, draws,
                                                              precision_inputs=sources)))
            if label == "common":
                b, d = A @ L, C @ L
                values.update(B=b, D=d, scaling=b-a, alt_selection=d-b, retained_scaling=d-c,
                              interaction=(d-b)-(c-a), total=d-a)
            detail.append(pd.DataFrame(values))
    return flow, pd.concat(detail, ignore_index=True) if detail else pd.DataFrame(
            columns=["feature","population","visit","A","B","C","D"]), pd.DataFrame(summaries)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("meta", "t1", "t2", "out"):
        p.add_argument("--"+k, type=Path, required=True)
    for k in ("genes", "alt1", "alt2"):
        p.add_argument("--"+k, type=Path)
    p.add_argument("--refs", nargs="+")
    rule = p.add_mutually_exclusive_group()
    rule.add_argument("--fraction", type=rank_fraction, default=.2)
    rule.add_argument("--threshold", type=float)
    p.add_argument("--ties", choices=["secondary", "error"], default="error")
    p.add_argument("--drop", choices=["low","high"], default="low")
    p.add_argument("--seed", type=int, default=552026)
    p.add_argument("--cap", type=int, default=100000)
    p.add_argument("--draws", type=int, default=10000)
    d = vars(p.parse_args(argv))
    for k in ("meta", "t1", "t2", "alt1", "alt2"):
        if d[k]:
            d[k] = keyed(d[k])
    if d["genes"]:
        d["genes"] = d["genes"].read_text(encoding="utf-8-sig").splitlines()
    out = d.pop("out")
    results = audit(**d)
    out.mkdir(parents=True, exist_ok=False)
    for name, table in zip(("flow", "features", "reference"), results):
        save(table, out/(name+".tsv"))


if __name__ == "__main__":
    main()
