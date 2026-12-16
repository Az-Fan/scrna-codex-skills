#!/usr/bin/env python3
"""Review trajectories from a locked representation. No expression reprocessing."""
from pathlib import Path
import argparse, json, hashlib, os, subprocess, sys, platform
from importlib.metadata import version
from importlib.util import find_spec

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    parser.add_argument('--execute',action='store_true')
    args=parser.parse_args()
    c=json.loads(Path(args.config).read_text())
    inp=c['input']
    from runtime import activate
    activate(c.get('python'))
    import pandas as pd
    import numpy as np
    import anndata as ad
    from scipy.sparse.csgraph import connected_components, minimum_spanning_tree
    from scipy import sparse
    from scipy.stats import spearmanr
    from sklearn.neighbors import NearestNeighbors
    out=Path(c['output'])
    if out.exists():parser.error('Choose a fresh output path')
    ks=c.get("neighbors",[20,10,30])
    if not isinstance(ks,list) or any(type(v) is not int for v in ks) or any(type(c[k]) is not int for k in ("dims","components","seed") if k in c):
        parser.error("Use integers for neighbors, dims, components and seed")
    seed=int(c.get('seed',42))
    methods=set(c.get('methods',['diffmap','paga','mst']))
    if not methods or methods-{'diffmap','paga','mst','dpt','curve','palantir','velocity'}:
        parser.error('Unknown or empty method list')
    root=c.get('root_cell')
    directed=methods & {'dpt','curve','palantir'}
    if directed and (not root or not isinstance(c.get('root_reason'),str) or not c['root_reason'].strip()):
        parser.error('Provide an exact root_cell and root_reason for directed ordering')
    if not str(c.get('representation','')).strip():parser.error('Describe embedding provenance')
    if 'velocity' in methods and not inp.get('h5ad'):parser.error('Velocity requires a layered H5AD')
    inputs=[Path(args.config),Path(__file__),Path(__file__).with_name('runtime.py')]
    def load(path):
        inputs.append(Path(path))
        return pd.read_table(path,dtype=str,keep_default_na=False).set_index('cell_id',verify_integrity=True)
    if inp.get('h5ad'):
        if inp.get('pcs') or inp.get('metadata'):parser.error('Choose one input type')
        inputs.append(Path(inp['h5ad']))
        data=ad.read_h5ad(inp['h5ad'])
        md=data.obs.copy()
        x=np.asarray(data.obsm[inp.get('obsm','X_pca')],dtype=float)
        if 'velocity' in methods:
            if not data.var_names.is_unique:parser.error('Velocity requires unique gene IDs')
            for key in ('spliced','unspliced'):
                if key not in data.layers:parser.error('Missing layer '+key)
                layer=data.layers[key]
                v=layer.data if sparse.issparse(layer) else np.asarray(layer)
                if not np.isfinite(v).all() or (v<0).any() or not (v>0).any() or not np.allclose(v,np.round(v)):
                    parser.error('Provide raw, nonnegative splicing counts')
    else:
        md=load(inp['metadata'])
        pcs=load(inp['pcs'])
        if set(md.index)!=set(pcs.index):parser.error('Barcode sets differ')
        x=pcs.loc[md.index].to_numpy(float)
    sm,gr=inp['sample'],inp['group']
    cond=inp.get('condition')
    for field in [sm,gr]+([cond] if cond else []):
        if field not in md or md[field].isna().any() or md[field].astype(str).str.strip().eq('').any():
            parser.error('Missing metadata '+field)
        md[field]=md[field].astype(str)
    if sm==gr or (cond and md.groupby(sm)[cond].nunique().max()!=1):
        parser.error('Check sample, group and condition mapping')
    if not md.index.is_unique or md.index.hasnans or (md.index.str.strip()=='').any():parser.error('Invalid cell IDs')
    dims=int(c.get('dims',min(30,x.shape[1])))
    d=int(c.get('components',10))
    if not ks or len(set(ks))!=len(ks) or not 2<=min(ks)<=max(ks)<len(md) or not 3<=d<len(md)-1:
        parser.error('Check neighbor and component counts against cell number')
    if not 2<=dims<=x.shape[1] or not np.isfinite(x).all():parser.error('Invalid PC matrix')
    x=x[:,:dims]
    if directed and root not in md.index:parser.error('Unknown root_cell')
    if 'palantir' in methods:
        endpoints=c.get('terminal_cells',[])
        if not isinstance(endpoints,list) or len(endpoints)<2 or len(set(endpoints))!=len(endpoints) or not set(endpoints)<=set(md.index) or root in endpoints:
            parser.error('Palantir needs at least two distinct terminal_cells, separate from the root')
    if 'curve' in methods:
        if c.get('terminal_cell') not in md.index or root==c.get('terminal_cell') or c.get('single_path_confirmed') is not True:
            parser.error('Curve requires a distinct terminal_cell and single_path_confirmed')
        inputs.append(Path(__file__).with_name('principal_curve.R'))
        subprocess.run([os.path.expanduser(c.get('rscript','Rscript')),'-e','stopifnot(requireNamespace("princurve",quietly=TRUE))'],check=True)
    for package in ['scanpy','igraph']+(['palantir'] if 'palantir' in methods else [])+(['scvelo'] if 'velocity' in methods else []):
        if find_spec(package) is None:parser.error('Missing package '+package)
    for field in inp.get('qc',[]):
        if not np.isfinite(pd.to_numeric(md[field])).all():parser.error('Missing or invalid QC '+field)
    if 'paga' in methods and md[gr].nunique()<2:parser.error('PAGA needs at least two groups')
    if 'mst' in methods and 'paga' not in methods:parser.error('mst requires paga')
    if methods & {'velocity','palantir'}:inputs.append(Path(__file__).with_name('optional.py'))
    print('Validated',len(md),'cells',md[sm].nunique(),'samples',md[gr].nunique(),'states',sorted(methods),flush=True)
    if not args.execute:return
    import scanpy as sc
    np.random.seed(seed)
    out.mkdir(parents=True)
    def save(df,name):df.to_csv(out/(name+'.tsv'),sep='\t',float_format='%.10g')
    md.index.name='cell_id'
    save(pd.crosstab(md[sm],md[gr]),'sample_counts')
    (out/'config.json').write_text(json.dumps(c,indent=2,ensure_ascii=False))
    with (out/'inputs.sha256').open('w') as f:
        for path in inputs:
            digest=hashlib.sha256()
            with path.open('rb') as src:
                for chunk in iter(lambda:src.read(1048576),b''):digest.update(chunk)
            print(digest.hexdigest(),path,sep='  ',file=f)
    packages=['scanpy','anndata','numpy','scipy','pandas','scikit-learn','igraph','matplotlib']
    (out/'versions.txt').write_text(platform.python_version()+'\n'+'\n'.join(p+' '+version(p) for p in packages)+'\n')
    obj=ad.AnnData(X=x.astype('float32'),obs=md[[sm,gr]].copy())
    obj.obsm['X_pca']=x
    obj.obs[gr]=pd.Categorical(md[gr])
    results=[];mix=[];pairs=[];notes=[]
    for k in ks:
        sc.pp.neighbors(obj,n_neighbors=k+1,use_rep='X_pca',transformer='sklearn',random_state=seed)
        graph=obj.obsp['connectivities']
        ncomp,lab=connected_components(graph,directed=False)
        idx,jdx=obj.obsp['distances'].nonzero()
        def cross(ii,jj,kind,sample,values):
            _,sizes=np.unique(values,return_counts=True)
            expected=1-np.sum(sizes*(sizes-1))/(len(values)*(len(values)-1))
            rate=(values[ii]!=values[jj]).mean()
            mix.append([k,kind,sample,len(values),len(ii),rate,expected,rate/expected if expected else np.nan])
        cross(idx,jdx,'state','pooled',md[gr].values)
        cross(idx,jdx,'sample','pooled',md[sm].values)
        for sample,pos in md.groupby(sm).indices.items():
            if len(pos)<=k:continue
            near=NearestNeighbors(n_neighbors=k).fit(x[pos]).kneighbors(return_distance=False)
            cross(np.repeat(np.arange(len(pos)),k),near.flatten(),'state',sample,md[gr].values[pos])
        results.append([k,ncomp,np.bincount(lab).max(),len(idx)])
        if 'paga' in methods:
            if not np.any(md[gr].values[idx]!=md[gr].values[jdx]):
                w=np.zeros((md[gr].nunique(),)*2)
            else:
                sc.tl.paga(obj,groups=gr,model='v1.2')
                w=obj.uns['paga']['connectivities'].toarray()
            labels=obj.obs[gr].cat.categories
            tree=minimum_spanning_tree(sparse.csr_matrix(-w)).toarray() if 'mst' in methods else np.zeros_like(w)
            for i,j in zip(*np.triu_indices(len(labels),1)):
                pairs.append([k,labels[i],labels[j],w[i,j],bool(tree[i,j] or tree[j,i])])
        if k==ks[0]:
            main_ad=obj.copy()
            cells=md[[sm,gr]+([cond] if cond and cond not in [sm,gr] else [])].copy()
            cells['component']=lab
    save(pd.DataFrame(results,columns=['k','components','largest','directed_edges']).set_index('k'),'graphs')
    save(pd.DataFrame(mix,columns=['k','axis','sample','cells','edges','cross_fraction','random_reference','ratio']).set_index('k'),'mixing')
    if pairs:save(pd.DataFrame(pairs,columns=['k','from','to','PAGA','forest']).set_index('k'),'connections')
    if results[0][1]>1:
        notes.append('Disconnected graph. Components need separate review.')
        if directed or 'velocity' in methods:
            save(cells,'cells')
            raise ValueError('Disconnected graph. Restrict to a defensible component before ordering.')
    sc.tl.diffmap(main_ad,n_comps=d+1,random_state=seed)
    ev=main_ad.uns['diffmap_evals'][1:].astype(float)
    dc=main_ad.obsm['X_diffmap'][:,1:].astype(float)
    ok=np.abs(1-ev)>1e-6
    if not ok.all():notes.append('Near-unit eigenvalues excluded from multiscale coordinates.')
    scaled=dc[:,ok]*ev[ok]/(1-ev[ok])
    save(pd.DataFrame({'eigenvalue':ev,'used_for_multiscale':ok},index=np.arange(1,len(ev)+1)),'eigenvalues')
    for j in range(d):cells['DC'+str(j+1)]=dc[:,j]
    multi=pd.DataFrame(scaled,index=cells.index,columns=['MS'+str(i+1) for i in np.flatnonzero(ok)])
    save(multi,'multiscale')
    if 'dpt' in methods:
        main_ad.uns['iroot']=md.index.get_loc(root)
        sc.tl.dpt(main_ad,n_dcs=d)
        cells['DPT']=main_ad.obs.dpt_pseudotime
    if 'palantir' in methods:
        endpoints=c.get('terminal_cells',[])
        if not isinstance(endpoints,list) or len(endpoints)<2 or len(set(endpoints))!=len(endpoints) or not set(endpoints)<=set(md.index) or root in endpoints:
            parser.error('Palantir needs at least two distinct terminal_cells, separate from the root')
    if 'curve' in methods:
        subprocess.run([os.path.expanduser(c.get('rscript','Rscript')),str(Path(__file__).with_name('principal_curve.R')),str(out/'multiscale.tsv'),root,c['terminal_cell'],str(seed),str(out/'curve.tsv')],check=True)
        curve=load(out/'curve.tsv').astype(float)
        cells['curve']=curve.df7
        save(curve.corr(method='spearman'),'curve_agreement')
    if 'palantir' in methods or 'velocity' in methods:
        from optional import extra
        extra(c,methods,main_ad,data if inp.get('h5ad') else None,cells,out,seed)
    orderings=[k for k in ['DPT','curve','Palantir'] if k in cells]
    if orderings and not np.isfinite(cells[orderings].to_numpy()).all():raise ValueError('Nonfinite pseudotime')
    if orderings:save(cells[orderings].corr(method='spearman'),'ordering_agreement')
    audit=[]
    for sample,sub in [('pooled',md),*md.groupby(sm)]:
        for var in ['DC1','DC2','DC3']+orderings:
            for qc in inp.get('qc',[]):
                audit.append([sample,var,qc,spearmanr(cells.loc[sub.index,var],pd.to_numeric(sub[qc])).statistic])
    if audit:save(pd.DataFrame(audit,columns=['sample','axis','QC','rho']).set_index('sample'),'qc')
    save(cells,'cells')
    from matplotlib import pyplot as plt
    plt.rcParams['pdf.fonttype']=42
    cols=[gr,sm]+orderings
    fig,axes=plt.subplots(1,len(cols),figsize=(4.6*len(cols),4.2),squeeze=False)
    for ax,col in zip(axes[0],cols):
        if col in orderings:
            fig.colorbar(ax.scatter(dc[:,0],dc[:,1],c=cells[col],s=3,rasterized=True),ax=ax,shrink=.55)
        else:
            for g,I in md.groupby(col).indices.items():ax.scatter(dc[I,0],dc[I,1],s=3,label=g,alpha=.62,rasterized=True)
            if md[col].nunique()<=12:ax.legend(fontsize=6,markerscale=2,frameon=False)
        ax.set(xlabel='DC1',ylabel='DC2',title=col)
        ax.spines[['top','right']].set_visible(False)
    fig.tight_layout();fig.savefig(out/'trajectory.pdf',dpi=300,facecolor='white');plt.close(fig)
    (out/'RESULTS.md').write_text('# Trajectory review\n\n'+str(len(md))+' cells, '+str(md[sm].nunique())+' samples. '+c['representation']+'\n\n'+
       'Inspect [embedding](trajectory.pdf), [sample counts](sample_counts.tsv) and [mixing](mixing.tsv). The random reference preserves label frequencies. Graph edges are undirected.\n\n'+
       ('Ordering is conditional on '+root+' ('+c['root_reason']+'). Pseudotime does not establish lineage or elapsed time.' if directed else 'No root or pseudotime was imposed.')+'\n\n'+' '.join(notes))
    from visual_delivery import supplemental
    supplemental(out,'trajectory')
    print('Complete',out)
if __name__=='__main__':main()
