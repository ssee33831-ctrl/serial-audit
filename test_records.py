"""Small exhaustive oracle for records.py. No study data. Run directly with --output file.tsv."""
from collections import Counter
from itertools import product
import argparse, csv
from pathlib import Path
import numpy as np
from records import Audit

SEED=217624
TOL=1e-10

def check(ok,name):
    if not ok:
        raise AssertionError(name)

def close(a,b):
    np.testing.assert_allclose(a,b,atol=2e-12,rtol=0)

def oracle(Y,h,f,s,counts):
    # Generate all exclusion patterns from binary strings, then filter by matching counts.
    # Compute group means directly. The oracle uses no weights, sorting or dynamic programming.
    n,p=Y.shape
    m=np.array(list(product((False,True),repeat=n)))
    valid=np.ones(len(m),bool)
    for response in (False,True):
        for level in set(s):
            cell=(h==response)&(s==level)
            valid &= m[:,cell].sum(1)==f[cell].sum()
    m=m[valid]
    def contrast(mask):
        return Y[~mask&~h].mean(0)-Y[~mask&h].mean(0)
    vals=np.vstack([contrast(z) for z in m])
    actual=contrast(f)
    obj=Audit(Y,h,f,s)
    check(len(vals)==obj.count,'number of feasible lists')
    close(actual,obj.value)
    lo,hi=obj.bounds()
    close(lo,vals.min(0))
    close(hi,vals.max(0))
    counts['designs']+=1
    counts['feasible_lists']+=len(m)
    counts['features']+=p
    counts['stratified_designs']+=int(len(set(s))>1)
    counts['unequal_retained_group_sizes']+=int((~h&~f).sum()!=(h&~f).sum())
    counts['zero_failure_designs']+=int(f.sum()==0)
    # Numerical zero may have different signs under equivalent arithmetic. Test the
    # internal orientation for that column and always exclude |value| <= TOL from targets.
    sign=np.sign(obj.value)
    nz=np.abs(actual)>TOL
    check((sign[nz]==np.sign(actual[nz])).all(),'orientation')
    summaries=[{} for _ in range(f.sum()+1)]
    for bits in product((False,True),repeat=int(f.sum())):
        a=np.zeros(n,bool)
        a[f]=bits
        sub=vals[m[:,a].all(1)]
        minimum=(sub*sign).min(0)
        close(obj.floor(a,sign),minimum)
        close(obj.floor(a,1),sub.min(0))
        close(obj.floor(a,-1),-sub.max(0))
        summaries[int(a.sum())][tuple(np.flatnonzero(a))]=minimum
        counts['verified_subsets']+=1
        counts['subset_completion_pairs']+=len(sub)
    optimum=np.vstack([np.vstack(list(step.values())).max(0) for step in summaries])
    close(obj.frontier(),optimum)
    close(optimum[-1],abs(actual))
    check((np.diff(optimum,axis=0)>=-TOL).all(),'monotone frontier')
    counts['frontier_cells']+=optimum.size
    for tau in [0.,.25,.5,1.,10.]:
        target=(abs(actual)>TOL)&(abs(actual)>=tau-TOL)
        check(np.array_equal(target,obj.target(tau)),'target rule')
        def passing(row):
            return (row>TOL)&(row>=tau-TOL)&target
        first=[next((i for i,row in enumerate(optimum) if passing(row)[j]),-1) for j in range(p)]
        check(np.array_equal(first,obj.minimum(tau)),'minimum budget')
        output=list(obj.shared(tau))
        check(len(output)==len(summaries),'shared budgets')
        for j,(reported,winner) in enumerate(output):
            scores={key:int(passing(val).sum()) for key,val in summaries[j].items()}
            best=max(scores.values())
            check(winner in scores and scores[winner]==best,'shared witness')
            expected=dict(records=j,subsets=len(scores),best=best,worst=min(scores.values()),
                          uniform_mean=sum(scores.values())/len(scores),
                          number_best=sum(z==best for z in scores.values()))
            check(reported==expected,'shared summary')
            counts['shared_budget_threshold_cases']+=1
            counts['strict_gaps_joint_vs_separate']+=int(best<sum(passing(optimum[j])))

def invalid(counts):
    x=np.ones((6,2));h=np.array([0,0,0,1,1,1]);f=[0,1,0,0,1,0]
    obj=Audit(x,h,f)
    for case in [lambda:Audit(x, h, [0,1,1,0,0,0]),lambda:Audit(x,[0]*6,f),
                 lambda:Audit(x,h,f,['a']*5),lambda:Audit(x,h,f,['a']*5+[None]),
                 lambda:Audit(x,h,f,['a']*5+[' ']),lambda:Audit(x,h,f,['a']*5+[np.nan]),
                 lambda:Audit(x[:,:0],h,f),lambda:Audit(x[:,0],h,f),lambda:Audit(x[:5],h,f),
                 lambda:Audit(x,h[:5],f),lambda:Audit(x,h,f[:5]),lambda:Audit(x,h,[2]*6),
                 lambda:Audit(x,[np.nan]*6,f),lambda:Audit(x*np.nan,h,f),lambda:Audit(x*np.inf,h,f),
                 lambda:obj.floor([True]*6,1),lambda:obj.floor([0]*5,1),lambda:obj.floor([4]*6,-1),
                 lambda:obj.minimum(-.01),lambda:obj.minimum(np.inf),lambda:obj.minimum(np.nan),
                 lambda:list(obj.shared(.25,limit=3))]:
        try:
            case()
        except ValueError:
            counts['invalid_inputs_rejected']+=1
        else:
            raise AssertionError('Invalid argument accepted')
    check(len(list(obj.shared(.25,limit=4)))==3,'inclusive search limit')
    check(list(obj.shared())==list(Audit(x,h,f,['all']*6).shared()),'default stratum')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    rng=np.random.default_rng(SEED)
    c=Counter()
    invalid(c)
    # All-tied, exact threshold, tiny margins, fully removed strata, and missing cells.
    h=np.repeat([False,True],4)
    x=np.outer((~h).astype(float),[0.,.25,-.25,.25-2e-10,.25-5e-11,5e-11,-2e-10,1.])
    oracle(x,h,np.array([1,1,0,0,1,1,0,0],bool),np.array([0,0,1,1,2,2,1,1]),c)
    oracle(x,h,np.zeros(8,bool),np.zeros(8,int),c)
    for k in range(160):
        low,high=rng.integers(2,6,size=2)
        h=np.repeat([False,True],[low,high])
        f=np.zeros(len(h),bool)
        for group in (h,~h):
            picks=rng.choice(np.flatnonzero(group),size=rng.integers(0,group.sum()-1),replace=False)
            f[picks]=True
        s=rng.integers(0,1+k%3,size=len(h))
        x=rng.integers(-12,13,size=(len(h),8))/4. if k%2 else rng.normal(size=(len(h),8))
        x[:,0]=1.
        x[:,1]=-x[:,2]
        j=rng.permutation(len(h))
        oracle(x[j],h[j],f[j],s[j],c)
    check(c['strict_gaps_joint_vs_separate']>0,'shared search not challenged')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(['check','count','status','seed'])
        for key in sorted(c):
            w.writerow([key,c[key],'PASS',SEED])
    print(dict(c))

if __name__=='__main__':
    main()
