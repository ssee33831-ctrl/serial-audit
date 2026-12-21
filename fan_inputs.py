# SPDX-License-Identifier: MIT
"""Build the NACI inputs locally from the processed Fan releases. Keep output private."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd
import h5py
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
HASHES = dict(
    bulk='c670a479ceb27b678f214fb3e13fcb97e56a80b651cc43bebf3aaf365dae98b5',
    atlas='aed676068fe14abe3006dfa584b51e215e0139e9afa72db63132ee9adfc090e9',
    workbook='f7825423588874f9ad9bdfcc96751915f5cdf09d122ca6b498b3013e72769f22',
    hgnc='806c55f9a3527fe220c9d99846677181534529f1231c76e97c015eaa51b96eed')
EPI9 = 'EPCAM CDH1 KRT18 KRT19 DSG3 DSC2 SERPINB5 CLDN7 PKP3'.split()
EPI4 = 'EPCAM KRT8 KRT18 KRT19'.split()
GENES = 'CEACAM6 ALDH1A3 MKI67 IRF1'.split()
LINEAGES = 'tumor_squamous fibroblast CD8_T CD4_T NK B_plasma myeloid endothelial'.split()


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def verify(path, key):
    with path.open('rb') as handle:
        digest = hashlib.file_digest(handle, 'sha256').hexdigest()
    check(digest == HASHES[key], 'Wrong input release for '+key)


def vector(z):
    if isinstance(z, h5py.Dataset):
        return z.asstr()[:]
    return np.append(z['categories'].asstr()[:], 'MISSING')[z['codes'][:]]


def lookup(hg, key):
    matches = defaultdict(set)
    for val, gene in hg[[key, 'symbol']].itertuples(index=False,name=None):
        if val:
            for name in val.split('|'):
                matches[name].add(gene)
    return {k: next(iter(v)) for k,v in matches.items() if len(v)==1}


def bulk_map(features, hg):
    approved = set(hg.symbol)
    previous = lookup(hg,'prev_symbol')
    names = [x if x in approved else previous.get(x) for x in features]
    freq = Counter(names)
    result = [(x,g) for x,g in zip(features,names) if g and freq[g]==1]
    return pd.DataFrame(result,columns=['source_feature_id','gene'])


def bulk_data(path, workbook, mapping):
    s1 = pd.read_excel(workbook, sheet_name='Table S1', header=2)
    s11 = pd.read_excel(workbook, sheet_name='Table S11', header=2)
    check(s1.Patient.is_unique and s11.Patient.is_unique and len(s11)==21,
          'Workbook patient keys do not meet the paired cohort specification')
    selection = s11.merge(s1,how='left',on='Patient',validate='1:1',sort=False)
    for key,value in [('Histology','squamous'),('RNA-Seq data','YES'),('scRNA-Seq data','NO'),('Analysis','NACT+ICB')]:
        check(selection[key].eq(value).all(), 'Study eligibility mismatch')
    check(s11.Response.value_counts().to_dict() == {'non-pCR':16, 'pCR':5}, 'Response coding')
    visits = [s+'_'+v for v in ['T1','T2'] for s in s11.Patient]
    with h5py.File(path) as f:
        obs = pd.DataFrame({k:vector(f['obs/'+k]) for k in ['_index','batch','NAC']}).set_index('_index')
        selected = obs.loc[obs.batch.eq('NACI')]
        check(obs.index.is_unique and len(selected)==42 and set(selected.index)==set(visits)
              and selected.loc[visits,'NAC'].tolist()==['pre']*21+['post']*21, 'NACI sample or visit mismatch')
        features = pd.Index(vector(f['var/_index']))
        check(features.is_unique and len(features)==20326, 'Processed bulk features')
        mat = pd.DataFrame(f['X'][:].astype(float).T, index=features, columns=obs.index)
    names = mapping.set_index('source_feature_id').gene
    check(len(names)==19735 and names.index.is_unique and names.is_unique and names.notna().all()
          and set(names.index) <= set(features), 'Incomplete bulk mapping')
    y = mat.loc[names.index, visits].set_axis(pd.Index(names.to_list())).sort_index()
    check(np.isfinite(y.values).all() and y.values.min()>=0 and y.sum().min()>0, 'Invalid bulk measurements')
    meta = pd.DataFrame({'case':['P%02d'%i for i in range(1,22)]*2,'time':['T1']*21+['T2']*21,
                        'non_pCR':np.tile(s11.Response.eq('non-pCR').astype(int),2)})
    meta.insert(0, 'id', meta.case+'_'+meta.time)
    y.columns = meta.id
    return meta, y/y.sum(axis=0)*1e6


def tissue(meta, full):
    x = np.log2(1+full)
    data = meta.copy()
    for name, genes in [('Epi9',EPI9), ('Epi4',EPI4)]:
        data[name] = x.loc[genes].mean(axis=0).values
    for g in GENES:
        data['Tissue_'+g] = x.loc[g].values
    return data


def atlas_raw(path):
    with h5py.File(path) as f:
        obs = f['obs']
        group, donor, can = (vector(obs[k]) for k in ('group','patient','tumor'))
        l0,l1,l2,l3 = (vector(obs['cell_type_l'+str(i)]) for i in range(4))
        tumour = can == 'Y'
        stromal = (~tumour) & (l0=='stromal') & (l1==l2)
        cond = [tumour & (l0=='epi') & (l1=='Squamous') & (l2=='Squamous'),
                stromal & (l1=='Fibroblast'),
                (~tumour) & (l1=='T') & (l2=='CD8 T'),
                (~tumour) & (l1=='T') & (l2=='CD4 T'),
                (~tumour) & (l1=='NK') & (l2=='NK'),
                (~tumour) & (l1=='B') & (np.isin(l2,['B','Plasma B']) |
                    ((l2=='MISSING') & np.isin(l3,['Plasma_B IGHA1','Plasma_B IGHG1']))),
                (~tumour) & (l1=='Myeloid') & np.isin(l2,['Macro','DC','Neutrophil','Mast']),
                stromal & (l1=='Endothelial')]
        category = np.select(cond, list(range(8)), default=8)
        persons = np.unique(donor[group=='CSCC'])
        check(len(persons)==14 and 'MISSING' not in persons, 'Expected 14 atlas donors')
        code = pd.Index(persons).get_indexer(donor)
        ix = np.where((group=='CSCC') & (category<8), category*14+code,112)
        n = np.bincount(ix,minlength=113)
        check(min(n[:112])>=20, 'Insufficient donor-lineage cell count')
        genes = vector(f['var/_index'])
        ptr = f['X/indptr'][:]
        sums = np.zeros((113,len(genes)),dtype=float)
        for start in range(0,len(ix),4000):
            end = min(start+4000, len(ix))
            sl = slice(ptr[start],ptr[end])
            values = np.expm1(f['X/data'][sl])
            x = csr_matrix((values,f['X/indices'][sl],ptr[start:end+1]-ptr[start]), shape=(end-start,len(genes)))
            pool = csr_matrix((np.ones(end-start),(ix[start:end],np.arange(end-start))),shape=(113,end-start))
            sums += (pool @ x).toarray()
        ref = (sums[:112]/n[:112,None]).reshape(8,14,-1).mean(axis=1).T
        return pd.DataFrame(ref,index=genes,columns=LINEAGES)


def reference(raw, rule, omit_residual=False):
    check(len(rule)==29225 and rule.gene.nunique()==29184 and
          np.array_equal(rule.feature_position, np.arange(1,29226)) and
          raw.index.equals(pd.Index(rule.source_feature_id)), 'Atlas source ordering')
    x = raw.set_axis(pd.Index(rule.gene))
    if omit_residual:
        x = x.loc[~rule.evidence.isin(['archived_profile_residual','alias']).to_numpy()]
    return x.groupby(level=0,sort=True).sum()


def assemble(meta, full, ref, solver):
    spec = solver.setup(full,ref)
    fit = solver.model(spec)
    meta = meta.copy()
    meta['project'] = fit['F'][0]
    reconstructed = pd.DataFrame(np.exp2(solver.recon(fit))-1,index=spec['genes'],columns=meta.id)
    check(np.isfinite(reconstructed.values).all(), 'Reconstruction unavailable')
    return meta, full.loc[spec['genes']], reconstructed


def run(args):
    for key in ('workbook','bulk','atlas','hgnc'):
        path = getattr(args,key)
        if path:
            verify(path,key)
    out = args.output
    check(not out.exists(), 'Use a new private output directory')
    b = pd.read_csv(HERE/'bulk_genes.tsv',sep='\t',keep_default_na=False)
    if args.hgnc:
        hg = pd.read_csv(args.hgnc,sep='\t',keep_default_na=False,dtype=str,low_memory=False)
        with h5py.File(args.bulk) as f:
            pd.testing.assert_frame_equal(b,bulk_map(vector(f['var/_index']),hg),check_dtype=False)
    m, full = bulk_data(args.bulk,args.workbook,b)
    t = tissue(m,full)
    if args.atlas:
        import sys
        from threadpoolctl import threadpool_limits
        check(args.solver_dir and (args.solver_dir/'solver.py').is_file(), 'Set --solver-dir to the directory containing solver.py (use --solver-dir . from the full source root)')
        sys.path.insert(0,str(args.solver_dir.resolve()))
        import solver
        rule = pd.read_csv(HERE/'atlas_genes.tsv',sep='\t',keep_default_na=False)
        raw = atlas_raw(args.atlas)
        ref = reference(raw,rule,omit_residual=args.omit_residual)
        with threadpool_limits(limits=1):
            m, y, z = assemble(m,full,ref,solver)
        check(len(y)==17970-int(args.omit_residual), 'Unexpected shared gene count')
        t['score'] = m.project
    out.mkdir(parents=True,exist_ok=False)
    t.to_csv(out/'tissue_private.tsv',sep='\t',float_format='%.15g',index=False)
    if args.atlas:
        ip = out/'inputs'
        ip.mkdir()
        m.to_csv(ip/'naci_meta.tsv',sep='\t',float_format='%.15g',index=False)
        for name,d in [('ref',ref),('naci',y),('recon',z)]:
            d.to_csv(ip/(name+'.tsv.gz'),sep='\t',float_format='%.15g',index_label='gene',
                     compression={'method':'gzip','mtime':0})
    print('Verified 21 pairs, 16 non-pCR, 5 pCR. All newly created output files must stay private.')


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('bulk', type=Path)
    parser.add_argument('workbook', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--hgnc', type=Path)
    parser.add_argument('--atlas', type=Path)
    parser.add_argument('--solver-dir', type=Path)
    parser.add_argument('--omit-residual',action='store_true',help='Sensitivity analysis excluding 23 uncertain atlas feature assignments')
    run(parser.parse_args())
