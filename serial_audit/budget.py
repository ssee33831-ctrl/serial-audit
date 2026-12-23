"""Fixed-budget verification of paired mean contrasts with an optimality bound.

Run from source with --help. Inputs follow records.py. No subject identifiers.
"""
from itertools import combinations
from math import comb, prod
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from .records import Audit, TOL
from .matrix import read_tsv


def _natural(n, name):
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 0:
        raise ValueError(name + " must be a nonnegative integer")
    return int(n)


def _alloc(sizes, budget):
    """Enumerate feasible per-cell quotas iteratively."""
    tail = np.cumsum([0] + sizes[::-1])[::-1]
    stack = [((), budget)]
    while stack:
        a, b = stack.pop()
        j = len(a)
        if j == len(sizes):
            yield a
        else:
            for r in range(min(sizes[j], b), max(0, b-int(tail[j+1]))-1, -1):
                stack.append((a+(r,), b-r))


class Budget:
    """Retain only actual nonzero targets; cache order statistics once."""
    def __init__(self, audit, threshold=.25):
        self.a = audit
        self.t = threshold
        self.target = target = audit.target(threshold)
        self.n = int(target.sum())
        self.rows = np.flatnonzero(audit.f)
        self.k = audit.k
        w = audit.w[:, target]*np.sign(audit.value[target])
        if not np.isfinite(w).all() or not np.isfinite(audit.value).all():
            raise ArithmeticError("overflow, rescale input")
        # Recheck near-tolerance results using the reference summation order.
        self.err = (128*np.finfo(float).eps*(len(w)+1) *
                    np.maximum(1., np.abs(w).sum(0)))
        if not np.isfinite(self.err).all():
            raise ArithmeticError("overflow, rescale input")
        self.base = audit._floor(np.zeros_like(audit.f), np.sign(audit.value))[target]
        self.groups, self.tails, self.solo, self.required = [], [], [], []
        self.costs = w[audit.f]
        for ix, r in zip(audit.cells, audit.r):
            if not r:
                continue
            m = len(ix)-r
            ids = np.searchsorted(self.rows, ix[audit.f[ix]])
            tail = np.sort(w[ix], axis=0)[m:]
            delta = np.maximum(0., tail-np.sort(self.costs[ids], axis=0))
            self.groups.append(ids)
            self.tails.append(tail)
            self.solo.append(np.vstack((np.zeros(self.n), np.cumsum(delta,axis=0))))
            # All other exclusions verified. Without this one, the best
            # retained value in the cell could be replaced by the omitted row.
            loss = np.maximum(0., w[ix[~audit.f[ix]]].max(0)-self.costs[ids]) if m else np.zeros((r,self.n))
            self.required.append(~self.hit(np.abs(audit.value[target])-loss+self.err))
        self.sizes = list(map(len, self.groups))
        self.cell = np.empty(self.k, int)
        for j, ids in enumerate(self.groups):
            self.cell[ids] = j

    def hit(self, y):
        return (y > TOL) & (y >= self.t-TOL)

    def gain(self, j, ids):
        if not len(ids):
            return 0.
        z = self.costs[list(ids)]
        if len(ids) == 1:
            return np.maximum(0., self.tails[j][0]-z[0])
        z.sort(axis=0)
        return np.maximum(0., self.tails[j][:len(ids)]-z).sum(0)

    def direct(self, ids):
        a = np.zeros_like(self.a.f)
        a[self.rows[list(ids)]] = True
        y = self.a._floor(a, np.sign(self.a.value))[self.target]
        return int(self.hit(y).sum())

    def _count(self, y, ids):
        if np.any(self.hit(y-self.err) != self.hit(y+self.err)):
            return self.direct(ids)
        return int(self.hit(y).sum())

    def score(self, ids):
        by = [[] for _ in self.groups]
        for i in ids:
            by[self.cell[i]].append(i)
        y = self.base.copy()
        for j, sel in enumerate(by):
            if sel:
                y += self.gain(j,sel)
        return self._count(y, ids)

    def envelope(self, quotas):
        # Each feature can pick its own cheapest rows, but must honour the
        # same cell quotas. A necessary-row relaxation adds a joint bound.
        y = self.base.copy()
        for d,q in zip(self.solo,quotas):
            y += d[q]
        ok = self.hit(y+self.err)
        for req,q in zip(self.required, quotas):
            ok &= (req.sum(0) <= q)
        upper = int(ok.sum())
        for req,q in zip(self.required, quotas):
            if not q or q == len(req):
                continue
            # Split one integer unit of credit over necessary rows in
            # this cell. Rounded-up credits keep the count conservative.
            c = req.sum(0)
            used = ok & (c>0)
            if not used.any():
                continue
            unit = 1 << 20
            weights = (unit+c[used]-1)//c[used]
            credit = (req[:,used]*weights).sum(1)
            extra = int(np.sort(credit)[-q:].sum())//unit
            upper = min(upper, int(ok.sum()-used.sum())+extra)
        return upper, np.flatnonzero(ok)

    def relaxed(self, b):
        # Each column may distribute b over cells independently.
        # Skip this optional tightening if the DP would dominate memory.
        upper,possible = self.envelope(tuple(min(b,n) for n in self.sizes))
        if (b+1)*len(possible)>3000000 or upper==0:
            return upper
        dp = self.base[possible][None,:]
        for gains in self.solo:
            new = np.full((min(b+1,len(dp)+len(gains)-1),len(possible)),-np.inf)
            for j in range(min(b+1,len(gains))):
                buf = new[j:j+len(dp)]
                np.maximum(buf,dp[:len(buf)]+gains[j,possible],out=buf)
            dp = new
        loose = self.hit(dp[b]+self.err[possible])
        need = np.zeros(len(possible),int)
        for req in self.required:
            need += req[:,possible].sum(0)
        ok = loose & (need<=b)
        free = int((ok & (need==0)).sum())
        used = ok & (need>0)
        if not used.any() or b==0:
            return min(upper,free)
        unit = 1<<20
        weights = (unit+need[used]-1)//need[used]
        credit = np.concatenate([(req[:,possible[used]]*weights).sum(1)
                                 for req in self.required])
        return min(upper,int(ok.sum()),free+int(np.sort(credit)[-b:].sum())//unit)

    def _pair_scan(self, active, q, keep, max_steps, bound, best, chosen):
        # Join two cell tables only on features still attainable under q.
        # The per-cell gain table is built once, independent of its partner.
        j, h = active
        def table(cell):
            picks = list(combinations(self.groups[cell],q[cell]))
            g = np.empty((len(picks), len(keep)))
            for a, ids in enumerate(picks):
                z = self.costs[np.ix_(ids,keep)]
                z.sort(axis=0)
                g[a] = np.maximum(0., self.tails[cell][:len(ids),keep]-z).sum(0)
            return picks,g
        left, x = table(j)
        right, z = table(h)
        x += self.base[keep]
        err = self.err[keep]
        step = max(1,300000//max(1,len(keep)*len(right)))
        seen = 0
        for start in range(0,len(left),step):
            y = x[start:start+step,None,:]+z
            m = min(len(y)*len(right),max_steps-seen)
            y = y.reshape(-1,len(keep))[:m]
            counts = self.hit(y).sum(1)
            near = self.hit(y-err).sum(1) != self.hit(y+err).sum(1)
            for pos in np.flatnonzero(near):
                a,b = divmod(pos,len(right))
                counts[pos] = self.direct(left[start+a]+right[b])
            ix = int(counts.argmax())
            if counts[ix]>best:
                a,b = divmod(ix,len(right))
                best, chosen = int(counts[ix]),left[start+a]+right[b]
            seen += m
            if seen >= max_steps or best >= bound:
                break
        return seen,best,chosen

    def solve(self, budget, max_sets=50000, max_alloc=128, rounds=1, samples=100, seed=9183):
        b = _natural(budget, "budget")
        cap = _natural(max_sets, "max_sets")
        lim = _natural(max_alloc, "max_alloc")
        passes = _natural(rounds, "rounds")
        ns = _natural(samples, "samples")
        if b > self.k:
            raise ValueError("budget exceeds the number of actual exclusions")
        total = comb(self.k,b)
        universe = tuple(range(self.k))
        chosen = ()
        evaluated = 0
        if b == self.k:
            chosen = universe
        else:
            for _ in range(b):
                opts = [i for i in universe if i not in chosen]
                pick = max(opts, key=lambda i:self.score(chosen+(i,)))
                evaluated += len(opts)
                chosen += (pick,)
        best = greedy = self.direct(chosen)
        rng = np.random.default_rng(seed)
        vals = []
        for _ in range(ns):
            cand = tuple(sorted(rng.choice(self.k,b,replace=False)))
            v = self.score(cand)
            vals.append(v)
            if v > best:
                best, chosen = v, cand
        for _ in range(passes):
            start = chosen
            for i in start:
                part = tuple(j for j in start if j!=i)
                for j in universe:
                    if j in start:
                        continue
                    v = self.score(part+(j,))
                    evaluated += 1
                    if v > best:
                        best, chosen = v, part+(j,)
            if chosen == start:
                break
        warm = best
        blocks = []
        full = True
        for ii, q in enumerate(_alloc(self.sizes,b)):
            if ii == lim:
                full = False
                break
            count = prod(comb(n,j) for n,j in zip(self.sizes,q))
            bound, _ = self.envelope(q)
            blocks.append((bound,count,q))
        # If the quota partition itself is too large, the global relaxation
        # uses at most b in each cell, allowing different totals by feature.
        if not full:
            upper = self.relaxed(b)
            stream = combinations(universe,b)
            blocks = [(upper,total,None)]
        else:
            assert sum(row[1] for row in blocks)==total
            blocks.sort(key=lambda row:(-row[0],row[1],row[2]))
        scanned = pruned = 0
        upper = best
        for bound,count,q in blocks:
            if best >= bound:
                pruned += count
                continue
            if scanned >= cap:
                upper = max(upper,bound)
                continue
            if q is not None:
                # Hold all cells but the largest combination family fixed
                # and reuse their gains while scanning the last family.
                active = sorted([j for j,v in enumerate(q) if v],
                                key=lambda j:comb(self.sizes[j],q[j]))
                visited = 0
                stack = [(0,(),self.base, None)]
                if len(active)==2 and min(count,cap-scanned)>=32:
                    _,keep = self.envelope(q)
                    entries = sum(comb(self.sizes[j],q[j]) for j in active)
                    if entries*max(1,len(keep),max(q))<=1800000 and entries<=min(20000,cap-scanned):
                        visited,best,chosen = self._pair_scan(active,q,keep,cap-scanned,bound,best,chosen)
                        scanned += visited
                        stack.clear()
                while stack and scanned < cap and best < bound:
                    depth,prev,y,it = stack[-1]
                    if depth == len(active):
                        v = self._count(y,prev)
                        if v > best:
                            best, chosen = v,prev
                        visited += 1
                        scanned += 1
                        stack.pop()
                        continue
                    j = active[depth]
                    if it is None:
                        it = combinations(self.groups[j], q[j])
                        stack[-1] = (depth,prev,y,it)
                    ids = next(it,None)
                    if ids is None:
                        stack.pop()
                    else:
                        stack.append((depth+1,prev+ids,y+self.gain(j,ids),None))
            else:
                visited = 0
                for ids in stream:
                    v = self.score(ids)
                    visited += 1
                    scanned += 1
                    if v > best:
                        best, chosen = v,ids
                    if best>=bound or scanned >= cap:
                        break
            if visited < count:
                if best >= bound:
                    pruned += count-visited
                else:
                    upper = max(upper,bound)
        upper = max(upper,best)
        if upper==best:
            pruned = total-scanned
        if self.direct(chosen)!=best:
            raise ArithmeticError("unstable boundary, rescale input")
        return dict(records=b,targets=self.n,choices=total,greedy=greedy,
                    samples=ns,sample_mean=float(np.mean(vals)) if vals else None,
                    sample_best=max(vals) if vals else None,heuristic=warm,
                    heuristic_steps=evaluated,partitioned=full,
                    enumerated=scanned,pruned=pruned,unresolved=total-scanned-pruned,
                    lower=best,upper=upper,gap=upper-best,optimal=best==upper), self.rows[list(chosen)]


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('pairs',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--budget',type=int,required=True,nargs='+')
    p.add_argument('--threshold',type=float,default=.25)
    p.add_argument('--max-sets',type=int,default=50000)
    p.add_argument('--max-alloc',type=int,default=128)
    p.add_argument('--rounds',type=int,default=1)
    p.add_argument('--samples',type=int,default=100)
    p.add_argument('--seed',type=int,default=9183)
    p.add_argument('--local-witness',action='store_true',
                   help='include private input row numbers, for local use only')
    args=p.parse_args(argv)
    d=read_tsv(args.pairs)
    for col in ['high','failed']:
        if col in d: d[col]=pd.to_numeric(d[col],errors='raise')
    if list(d.columns[:3])!=['high','failed','stratum']:
        p.error('the first three fields must be high, failed and stratum')
    obj=Budget(Audit(d.iloc[:,3:],d.high,d.failed,d.stratum),args.threshold)
    results=[]
    for b in args.budget:
        res,ids=obj.solve(b,args.max_sets,args.max_alloc,args.rounds,args.samples,args.seed)
        if args.local_witness:
            res['private_rows_1_based']=','.join(str(i+1) for i in ids)
        results.append(res)
    args.out.mkdir(parents=True,exist_ok=False)
    pd.DataFrame(results).to_csv(args.out/'budget.tsv',sep='\t',index=False)


if __name__=='__main__':
    main()
