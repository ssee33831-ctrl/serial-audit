"""Re-estimate from the processed Fan atlas without any historical fitted matrices."""
from pathlib import Path
import h5py,numpy as np,pandas as pd
from atlas import cat
from scipy.sparse import csr_matrix
from threadpoolctl import threadpool_limits
def reference(path,labels,key):
 assert np.array_equal(key.feature_position,np.arange(1,29226)) and key.gene.nunique()==29184
 names=pd.Index(sorted(set(key.gene)))
 idx=names.get_indexer(key.gene)
 with h5py.File(path) as f:
  obs=pd.DataFrame({v:cat(f['obs/'+v]) for v in ['group','patient']})
  obs['compartment']=labels
  ids,keys=pd.factorize(pd.MultiIndex.from_frame(obs),sort=True)
  n=np.bincount(ids)
  ptr=f['X/indptr'][:]
  means=np.zeros((len(keys),len(key)),float)
  for a in range(0,len(ids),4000):
   b=min(len(ids),a+4000)
   sl=slice(ptr[a],ptr[b])
   x=csr_matrix((np.expm1(f['X/data'][sl]),f['X/indices'][sl],ptr[a:b+1]-ptr[a]),shape=(b-a,len(key)))
   pool=csr_matrix((np.ones(b-a),(ids[a:b],np.arange(b-a))),shape=(len(keys),b-a))
   means+=(pool@x).toarray()
 col=csr_matrix((np.ones(len(idx)),(np.arange(len(idx)),idx)),shape=(len(idx),len(names)))
 means=(col.T@(means/n[:,None]).T).T
 meta=pd.DataFrame(list(keys),columns=['group','patient','compartment'])
 ref={}
 for t in 'tumor_squamous fibroblast CD8_T CD4_T NK B_plasma myeloid endothelial'.split():
  keep=(n>=20)&meta.group.eq('CSCC').values&meta.compartment.eq(t).values
  assert keep.sum()==14
  ref[t]=means[keep].mean(axis=0)
 return pd.DataFrame(ref,index=names)

