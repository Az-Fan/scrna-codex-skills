"""Optional real backends for directed analyses. Never create synthetic layers."""
from importlib.metadata import version
import numpy as np
import pandas as pd

def extra(c, methods, adata, source, cells, out, seed):
    k=c.get('neighbors',[20])[0]
    if 'palantir' in methods:
        import palantir
        # Use the same sc06 multiscale diffusion coordinates as the curve.
        feats=pd.read_table(out/'multiscale.tsv',index_col=0)
        feats.index=cells.index
        end=c.get('terminal_cells')
        if not end or len(set(end))!=len(end) or not set(end)<=set(cells.index) or c['root_cell'] in end:
            raise ValueError('Choose distinct terminal_cells and a separate root_cell')
        res=palantir.core.run_palantir(feats,early_cell=c['root_cell'],terminal_states=end,
             use_early_cell_as_start=True,num_waypoints=min(int(c.get('waypoints',1200)),len(feats)),
             knn=k,n_jobs=1,seed=seed)
        cells['Palantir']=res.pseudotime.reindex(cells.index)
        cells['entropy']=res.entropy.reindex(cells.index)
        probs=res.branch_probs.reindex(cells.index)
        if not np.isfinite(probs.to_numpy()).all() or not np.isfinite(cells.Palantir).all():
            raise ValueError('Nonfinite Palantir output')
        probs.to_csv(out/'branch_probabilities.tsv',sep='\t')
        with (out/'versions.txt').open('a') as f:f.write('palantir '+version('palantir')+'\n')
    if 'velocity' in methods:
        import scvelo as scv
        import scanpy as sc
        import anndata as ad
        layers={key:source.layers[key].astype('float32').copy() for key in ('spliced','unspliced')}
        a=ad.AnnData(X=layers['spliced'].copy(),obs=adata.obs.copy(),var=source.var[[]].copy(),layers=layers)
        a.obsm['X_pca']=adata.obsm['X_pca'].copy()
        for key in ('spliced','unspliced'):cells[key+'_counts']=np.asarray(a.layers[key].sum(axis=1)).ravel()
        scv.pp.filter_and_normalize(a,min_shared_counts=int(c.get('min_shared_counts',20)))
        if a.n_vars<5:raise ValueError('Too few genes after splicing support screen')
        sc.pp.log1p(a)
        sc.pp.neighbors(a,n_neighbors=k+1,use_rep='X_pca',random_state=seed,transformer='sklearn')
        scv.pp.moments(a,n_neighbors=None,n_pcs=None)
        scv.tl.velocity(a,mode='stochastic',fit_offset=c.get('fit_offset',True),use_highly_variable=False)
        if a.var['velocity_genes'].sum()<3:raise ValueError('Too few fitted velocity genes')
        scv.tl.velocity_graph(a,n_jobs=1)
        scv.tl.velocity_confidence(a)
        cells['velocity_confidence']=a.obs.velocity_confidence
        cells['velocity_length']=a.obs.velocity_length
        if not np.isfinite(cells.velocity_confidence).all():raise ValueError('Nonfinite velocity confidence')
        a.var.to_csv(out/'velocity_genes.tsv',sep='\t')
        from scipy.sparse import save_npz
        for field in ('velocity_graph','velocity_graph_neg'):
            save_npz(out/(field+'.npz'),a.uns[field])
        a.write_h5ad(out/'velocity.h5ad',compression='gzip')
        with (out/'versions.txt').open('a') as f:f.write('scvelo '+version('scvelo')+'\n')
