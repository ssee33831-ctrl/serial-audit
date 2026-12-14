"""Prepare NACI inputs locally from published files plus locally supplied gene harmonisation.
The working directory contains coded patient information and must stay private.
"""
from pathlib import Path
import argparse, hashlib
import h5py, numpy as np, pandas as pd
from threadpoolctl import threadpool_limits
from atlas import derive
from refit import reference
from solver import model, setup, recon


def load(directory, out):
    def table(filename):
        return pd.read_csv(directory/filename, sep='\t', keep_default_na=False)
    expected = pd.read_csv(Path(__file__).with_name('Input_hashes.tsv'), sep='\t')
    for name, digest in expected.itertuples(index=False):
        with (directory/name).open('rb') as f:
            if hashlib.file_digest(f, 'sha256').hexdigest() != digest:
                raise ValueError('Different source release: ' + name)
    meta = pd.read_excel(directory/'Fan_Supplementary_Tables.xlsx', sheet_name='Table S11', header=2)
    assert len(meta)==21 and meta.Patient.is_unique and set(meta.Response)=={'non-pCR','pCR'}
    keys = [(k+'_'+visit) for visit in ['T1','T2'] for k in meta.Patient]
    with h5py.File(directory/'Fan_mRNA.h5ad') as f:
        x = pd.DataFrame(f['X'][:].astype(float).T,index=f['var/_index'].asstr()[:],columns=f['obs/_index'].asstr()[:])
        visit = f['obs/NAC/categories'].asstr()[:][f['obs/NAC/codes'][:]]
        assert x.columns.is_unique and x.index.is_unique and set(keys).issubset(x.columns)
        assert visit[x.columns.get_indexer(keys)].tolist()==['pre']*21+['post']*21
    g = table('bulk_genes.tsv').set_index('source_feature_id').gene
    assert g.index.is_unique and not g.eq('').any() and set(g.index) <= set(x.index)
    mat = x.loc[g.index, keys].rename(index=g.to_dict()).groupby(level=0).sum()
    assert len(mat)==19735 and (mat.sum()>0).all()
    clinical = pd.DataFrame({'case':['C%02d'%i for i in range(1,len(meta)+1)]*2,
                             'time':['T1']*len(meta)+['T2']*len(meta),
                             'non_pCR':np.tile(meta.Response.eq('non-pCR').astype(int),2)})
    clinical.insert(0, 'id', clinical.case+'_'+clinical.time)
    lin = mat/mat.sum()*1e6
    lin.columns = clinical.id
    path = directory/'all_scRNAseq.h5ad'
    _, labels = derive(path)
    atlas_key = table('atlas_genes.tsv')
    assert not atlas_key.gene.eq('').any()
    ref = reference(path, labels, atlas_key)
    spec = setup(lin, ref)
    assert len(spec['genes'])==17970
    fit = model(spec)
    clinical['project'] = fit['F'][0]
    study = pd.DataFrame(np.exp2(recon(fit))-1,index=spec['genes'],columns=clinical.id)
    assert np.isfinite(study.values).all() and np.allclose(study.sum(), 1e6)
    out.mkdir(exist_ok=False, parents=True)
    for name,df in [('naci',lin.loc[spec['genes']]),('recon',study),('ref',ref)]:
        df.to_csv(out/(name+'.tsv.gz'),sep='\t',float_format='%.15g',index_label='gene',
                  compression=dict(method='gzip',compresslevel=3,mtime=0))
    clinical.to_csv(out/'naci_meta.tsv', sep='\t',float_format='%.15g',index=False)
    print('Prepared', len(clinical), 'coded visits and', len(ref.columns), 'reference lineages locally.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('workspace', type=Path)
    args=p.parse_args()
    with threadpool_limits(1):
        load(args.source, args.workspace/'InstaPrism_Expression'/'inputs')
