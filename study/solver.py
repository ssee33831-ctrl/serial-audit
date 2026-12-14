"""Study estimator functions for the paired NACI example."""
import numpy as np
from scipy.optimize import minimize
BANNED=('MT-','RPL','RPS','MRP','HBA','HBB','IGHV','IGKV','IGLV','TRAV','TRBV','MALAT1','NEAT1','XIST')
def norm(x):
    t=x.sum(0,keepdims=True)
    assert np.all(t>0)
    return x/t
def setup(df,ref,avoid=(),ambient=.05,top=250):
    names=sorted(df.index.intersection(ref.index))
    r=ref.loc[names].to_numpy(float,copy=True)
    a=r[:,1:].max(1)
    masked=(a>=.50)&(r[:,0]<ambient*a)
    r[masked,0]=0
    keep=np.array([not x.startswith(BANNED) and x not in avoid for x in names])
    sig=np.zeros(len(names),bool)
    for i in range(r.shape[1]):
        ratio=(r[:,i]+.02)/(np.delete(r,i,axis=1).max(1)+.05)
        candidates=np.flatnonzero(keep & (r[:,i]>=.15) & (ratio>=1.8))
        sig[candidates[np.argsort(-ratio[candidates],kind='stable')[:top]]]=True
    assert sig.sum()>=r.shape[1] and np.linalg.matrix_rank(r[sig])==r.shape[1]
    return {'genes':np.array(names),'samples':df.columns.to_numpy(),'lin':ref.columns.to_numpy(),'sig':sig,'masked':masked,'R':norm(r),'X':norm(df.loc[names].to_numpy(float))}
def solve(A,x0,fn):
    opt=minimize(fn,x0,method='SLSQP',jac=True,bounds=[(0.,1.)]*A.shape[1],constraints=[{'type':'eq','fun':lambda x:x.sum()-1,'jac':lambda x:np.ones_like(x)}],options={'ftol':1e-13,'maxiter':400})
    if not opt.success: raise ValueError(opt.message)
    return norm(opt.x.clip(0)[:,None]).ravel()
def em(X,R,sig,tol=1e-8,imax=400):
    # marker-set likelihood. theta denotes marker weights, F denotes full shared-space fractions.
    s=R[sig].sum(0)
    A=np.ascontiguousarray(R[sig]/s)
    Y=np.ascontiguousarray(norm(X[sig]))
    if np.any((A.sum(1)==0)&(Y.sum(1)>0)):raise ValueError('unsupported marker')
    th=np.full((R.shape[1],X.shape[1]),1/R.shape[1])
    active=np.arange(X.shape[1])
    for i in range(imax):
        cur=th[:,active]
        updated=norm(cur*(A.T@(Y[:,active]/np.maximum(A@cur,1e-18))))
        th[:,active]=updated
        active=active[np.max(abs(updated-cur),axis=0)>tol]
        if not len(active):break
    # Solve boundary optima directly when multiplicative updates remain slow.
    for ix in active:
        y=Y[:,ix]
        def obj(u):
            p=np.maximum(A@u,1e-18)
            return -y@np.log(p),-(A.T@(y/p))
        th[:,ix]=solve(A,th[:,ix],obj)
    F=norm(th/s[:,None])
    assert np.allclose(F.sum(0),1,atol=1e-9)
    return F,th
def lsq(X,R,sig):
    # Unweighted residuals on measured marker abundances. No marker-specific column renormalization.
    A=R[sig];Y=X[sig]
    scale=np.linalg.norm(A,'fro')**2/A.shape[1]
    H=A.T@A/scale
    b=A.T@Y/scale
    x0=np.full(A.shape[1],1/A.shape[1])
    return np.stack([solve(A,x0,lambda x: (x@H@x*.5-x@b[:,i],H@x-b[:,i])) for i in range(Y.shape[1])],axis=1)
def model(S,cal=True,train=None,test=None,algo='em',**kw):
    X,R,sig=S['X'],S['R'],S['sig']
    eta=np.ones(len(R))
    train=slice(None) if train is None else train
    test=slice(None) if test is None else test
    if cal:
        F0=em(X[:,train],R,sig,**kw)[0]
        expect=R@F0.mean(1)
        eta=np.clip(np.divide(X[:,train].mean(1),expect,out=eta,where=expect>1e-12),.05,20.)
    C=R*eta[:,None]
    A=norm(C)
    if algo=='em':F,theta=em(X[:,test],A,sig,**kw)
    else:
        F=lsq(X[:,test],A,sig)
        theta=norm(F*A[sig].sum(0)[:,None])
    return {'A':A,'F':F,'theta':theta,'eta':eta,'s':C[sig].sum(0),'t':C.sum(0),'X':X[:,test]}
def recon(M,fb=.03,fd=.10,tau=.15,prior=.05,shrink=True):
    A,F,X=M['A']*1e6,M['F'],M['X']*1e6
    f=F[0]
    m=A[:,0:1]*f
    bg=A[:,1:]@F[1:]
    w=m/np.maximum(m+bg,1e-8)
    z=w*X/np.maximum(f,fb)
    if shrink:
        g=w*f/(f+tau)
        z=(1-g)*z+g*np.maximum(prior*A[:,0:1],(X-bg)/np.maximum(f,fd))
    col=z.sum(0)
    # Exact zero fitted malignant mass never yields cell-specific expression.
    Z=np.log2(1+1e6*np.divide(z,col,out=np.full_like(z,np.nan),where=(f>1e-8)&(col>1e-8)))
    return Z
