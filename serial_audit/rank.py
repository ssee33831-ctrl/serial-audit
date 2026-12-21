"""Sharp bounds for mean contrasts after deleting the k lowest interval scores.

Inputs are complete paired measurements on a fixed scale. All resolutions of
ties are allowed. Each lower/upper endpoint is attainable *separately*.
The artificial ordering of equal lower limits affects only the partition.
"""
import math
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .records import check_alignment


def blocks(lo, hi, k, rule="interval"):
    """Partition by the last excluded item in stable lower-endpoint order.

    Each yielded pair is (always retained, flexible). All other items are out.
    For the 'individual' relaxation use marginal membership constraints only.
    """
    n = len(lo)
    none = np.zeros(n, bool)
    if k == 0:
        yield ~none, none
    elif rule == "counts":
        yield none, ~none
    elif rule == "individual":
        # Can be excluded if at most k-1 others must precede this item.
        maybe_out = (hi[:, None] < lo[None, :]).sum(0) < k
        # Can be retained if at least k others can precede this item.
        maybe_in = (lo[:, None] <= hi[None, :]).sum(0) - 1 >= k
        yield ~maybe_out, maybe_in & maybe_out
    elif rule == "interval":
        order = np.argsort(lo, kind="stable")
        for j in range(k-1, n):
            p = order[j]
            must_out = hi < lo[p]
            if must_out.sum() >= k:
                break
            flex = none.copy()
            flex[order[:j]] = True
            flex &= ~must_out
            kept = none.copy()
            kept[order[j+1:]] = True
            yield kept, flex
    else:
        raise ValueError("Unknown comparison")


def bounds(y, high, lo, hi, k, keep_high=None, rule="interval"):
    """Return sharp lower and upper endpoints, total and unsupported set counts.

    y: n by g array. high: 0/1 response. lo, hi: n-element closed intervals.
    k: excluded count. keep_high: optional exact count of retained high responders.
    Sets with fewer than two from either group are counted but not estimated.
    """
    check_alignment(y, high, lo, hi)
    y = np.asarray(y, float)
    h = np.asarray(high)
    l, u = np.asarray(lo, float), np.asarray(hi, float)
    n = len(h)
    if (y.ndim != 2 or not y.shape[1] or y.shape[0] != n or
            h.shape != (n,) or l.shape != h.shape or u.shape != h.shape or
            not np.isin(h,[0,1]).all() or not np.all(l <= u) or
            not all(np.isfinite(v).all() for v in (y,l,u))):
        raise ValueError("Need finite aligned measurements, binary groups and ordered intervals")
    def count(x):
        return isinstance(x, (int, np.integer)) and not isinstance(x,(bool,np.bool_)) and 0 <= x <= n
    if not count(k) or (keep_high is not None and not count(keep_high)) or rule not in ('counts','individual','interval'):
        raise ValueError("Invalid rule or count")
    k = int(k)
    if keep_high is not None:keep_high=int(keep_high)
    h = h.astype(bool)
    bot = np.full(y.shape[1], np.inf)
    top = -bot
    total = invalid = 0
    # Tied intervals can give quadratically many supported splits across pivots.
    # Only the two extreme retained high-group sizes are part of the result.
    high_min = high_max = None
    for kept, free in blocks(l,u,int(k),rule):
        base = [int((kept & z).sum()) for z in (~h,h)]
        size = [int((free & z).sum()) for z in (~h,h)]
        left = n-k-sum(base)
        if left < 0 or left > sum(size):
            continue
        prefix = []
        for sign,z in [(1,~h),(-1,h)]:
            v = np.sort(sign*y[free & z], axis=0)
            prefix.append((sign*y[kept & z].sum(0),
                           np.vstack([np.zeros(y.shape[1]),v.cumsum(0)]), np.vstack([np.zeros(y.shape[1]),v[::-1].cumsum(0)])))
        for j in range(max(0,left-size[0]), min(left,size[1])+1):
            if keep_high is not None and base[1]+j != keep_high:
                continue
            a = [left-j, j]
            m = [base[g]+a[g] for g in range(2)]
            ways = math.comb(size[0],a[0])*math.comb(size[1],a[1])
            total += ways
            if min(m) < 2:
                invalid += ways
                continue
            if high_min is None or m[1] < high_min:
                high_min = m[1]
            if high_max is None or m[1] > high_max:
                high_max = m[1]
            lower = upper = 0.
            for g,(fixed,cs,rev) in enumerate(prefix):
                lower = lower+(fixed+cs[a[g]])/m[g]
                upper = upper+(fixed+rev[a[g]])/m[g]
            bot = np.minimum(bot, lower)
            top = np.maximum(top, np.maximum(lower,upper))
    info = dict(sets=total,unsupported=invalid,valid=total-invalid,
                high_min=high_min,high_max=high_max)
    if high_min is None:
        bot.fill(np.nan)
        top.fill(np.nan)
    elif not np.isfinite([bot, top]).all():
        raise ArithmeticError("Interval overflow, rescale input")
    return bot,top,info


def main(argv=None):
    from .matrix import keyed
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ('meta','t1','t2','out'):
        cli.add_argument('--'+k,required=True,type=Path)
    cli.add_argument('--exclude',type=int,required=True)
    cli.add_argument('--keep-high',type=int)
    args = cli.parse_args(argv)
    meta,t1,t2 = [keyed(p) for p in (args.meta,args.t1,args.t2)]
    if (not all(x.index.is_unique and all(str(k).strip()==k and k for k in x.index) and set(x.index)==set(meta.index) for x in (meta,t1,t2))
            or set(t1)!=set(t2) or not {'high','lower','upper'} <= set(meta)):
        raise ValueError("Expected identical unique patients and gene sets. Require high, lower, upper.")
    data = [d.loc[meta.index,t1.columns].to_numpy(float) for d in (t1,t2)]
    a,b,r = bounds(data[1]-data[0],meta.high.to_numpy(float),
                   meta.lower,meta.upper,args.exclude,args.keep_high)
    args.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame([r]).to_csv(args.out/'support.tsv',sep='\t',index=False,na_rep='NA')
    pd.DataFrame(dict(feature=t1.columns,lower=a,upper=b)).to_csv(
        args.out/'bounds.tsv',sep='\t',index=False,na_rep='NA',float_format='%.12g')
    print(r)


if __name__ == '__main__':
    main()
