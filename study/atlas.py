"""Derive the reference annotation locally from the processed atlas."""
import numpy as np,pandas as pd,h5py
def cat(obj):
    if isinstance(obj,h5py.Dataset):return obj.asstr()[:]
    vals=np.append(obj['categories'].asstr()[:],'MISSING')
    return vals[obj['codes'][:]]
def derive(path):
    with h5py.File(path) as f:
        obs=pd.DataFrame({v:cat(f['obs/'+v]) for v in ['group','patient','tumor','cell_type_l0','cell_type_l1','cell_type_l2','cell_type_l3']})
        print(obs.shape)
        l0,l1,l2,l3=[obs['cell_type_l'+str(i)].to_numpy() for i in range(4)]
        can=(obs['tumor']=='Y').values
        lin=np.select([can&(l1=='Squamous')&(l2=='Squamous')&(l0=='epi')&obs.group.eq('CSCC').values,
                      ~can&(l0=='epi')&(l1==l2)&(l1=='Squamous'),~can&(l0=='epi')&(l1==l2)&(l1=='Glandular'),
                      ~can&(l0=='stromal')&(l1==l2)&(l1=='Fibroblast'),~can&(l0=='stromal')&(l1==l2)&(l1=='Myocyte'),
                      ~can&(l0=='stromal')&(l1==l2)&(l1=='Endothelial'),
                      ~can&(l1=='T')&(l2=='CD8 T'),~can&(l1=='T')&(l2=='CD4 T'),~can&(l1=='NK')&(l2=='NK'),
                      ~can&(l1=='B')&(np.isin(l2,['B','Plasma B'])|((l2=='MISSING')&np.isin(l3,['Plasma_B IGHA1','Plasma_B IGHG1']))),
                      ~can&(l1=='Myeloid')&np.isin(l2,['Macro','DC','Neutrophil','Mast'])],
                      ['tumor_squamous','normal_squamous','glandular','fibroblast','myocyte','endothelial','CD8_T','CD4_T','NK','B_plasma','myeloid'],default='hold')
        obs['compartment']=lin
        ids,keys=pd.factorize(pd.MultiIndex.from_frame(obs[['group','patient','compartment']]),sort=True)
        n=np.bincount(ids)
    meta=pd.DataFrame(list(keys),columns=['group','patient','compartment'])
    meta['n_cells']=n
    meta['kept']=n>=20
    profile_summary=meta.groupby(['group','compartment'],as_index=False).agg(cells=('n_cells','sum'),n_donors=('patient','nunique'),eligible=('kept','sum'))
    return profile_summary,lin
