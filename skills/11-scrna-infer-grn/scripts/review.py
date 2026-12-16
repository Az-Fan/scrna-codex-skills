"""Review an existing regulon handoff without importing the inference runtime."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.spatial.distance import jensenshannon
from scipy.stats import t as student, hypergeom


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(file):
    h = hashlib.sha256()
    with open(file, 'rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def table(file):
    return pd.read_table(file, dtype=str, keep_default_na=False)


def indexed(file, ids=None):
    x = table(file).set_index('cell_id', verify_integrity=True)
    require(not (x.index == '').any(), 'Empty cell ID')
    if ids is not None:
        require(set(x.index) == set(ids), f'Cell IDs differ in {file}')
        x = x.loc[ids]
    return x


def bh(series):
    p = series.dropna().sort_values()
    q = p * len(p) / np.arange(1, len(p)+1)
    return q.iloc[::-1].cummin().clip(upper=1).reindex(series.index)


def read_sets(file):
    sets = {}
    for line in Path(file).read_text().splitlines():
        name, _, *genes = line.split('\t')
        require(name and name not in sets and genes and all(genes), 'Invalid/duplicate GMT set '+name)
        sets[name] = set(genes)
    return sets


def specificity(a, m, save):
    # Standard cell-level RSS and a separate equal-animal score.
    rows = []
    for animal, cells in [('pooled', a.index), *m.groupby('sample_id').groups.items()]:
        x = a.loc[cells].to_numpy()
        valid = x.sum(0) > 0
        for cl, idx in m.loc[cells].groupby('cluster').groups.items():
            p = cells.isin(idx).astype(float)[:, None]
            rss = np.full(a.shape[1], np.nan)
            rss[valid] = 1-jensenshannon(x[:, valid], p, base=2, axis=0)
            rows.append(pd.DataFrame(dict(sample_id=animal, cluster=cl, regulon=a.columns, rss=rss)))
    data = pd.concat(rows)
    save(data, 'rss_by_sample')
    groups = ['cluster','regulon']
    pooled = data[data.sample_id=='pooled'].set_index(groups).rss
    agg = data[data.sample_id!='pooled'].groupby(groups).rss.agg(['mean','count'])
    agg['pooled'] = pooled
    save(agg.reset_index(), 'rss')
    return agg['mean'].unstack(0)


def effects(x, groups, contrasts, scope, minimum):
    rows = []
    for name, weights in contrasts.items():
        parts = [x.loc[x.index.intersection(groups[groups==key].index)].values for key in weights]
        sizes = [len(v) for v in parts]
        record = pd.DataFrame(dict(scope=scope, contrast=name, regulon=x.columns,
            counts=','.join(map(str,sizes)), min_n=min(sizes), delta=np.nan,
            loo_min=np.nan, loo_max=np.nan, stable=False, p=np.nan))
        if min(sizes):
            d = sum(w*v.mean(0) for w,v in zip(weights.values(),parts))
            record['delta'] = d
            if min(sizes)>=2:
                loo = np.vstack([d+w*(v.mean(0)-v)/(len(v)-1) for w,v in zip(weights.values(),parts)])
                record['loo_min'], record['loo_max'] = loo.min(0), loo.max(0)
                record['stable'] = (loo*d>0).all(0)
            if min(sizes)>=minimum:
                terms = np.array([w*w*v.var(0,ddof=1)/len(v) for w,v in zip(weights.values(),parts)])
                with np.errstate(invalid='ignore', divide='ignore'):
                    df = terms.sum(0)**2 / ((terms**2)/(np.array(sizes)[:,None]-1)).sum(0)
                    record['p'] = 2*student.sf(abs(d)/np.sqrt(terms.sum(0)),df)
        rows.append(record)
    return rows


def modules(x, edges, save, cutoff):
    import networkx as nx
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from scipy.stats import rankdata
    x = x.loc[:, x.std()>0]
    require(min(x.shape)>=3,'CSI needs >=3 variable regulons and >=3 sample-cluster units')
    cor = x.corr().values
    np.fill_diagonal(cor,np.inf)
    below = rankdata(cor, axis=1, method='min')-1
    csi = (below+below.T)/(2*(len(cor)-2))
    np.fill_diagonal(csi,1.)
    save(pd.DataFrame(csi,index=x.columns,columns=x.columns).reset_index(),'csi')
    z = linkage(squareform(1-csi), method='average')
    ids = fcluster(z, t=1-cutoff, criterion='distance')
    save(pd.DataFrame(dict(regulon=x.columns,module=ids)), 'coactivity')
    tf = set(edges.tf)
    net = edges[edges.target.isin(tf) & (edges.tf!=edges.target)]
    save(net,'tf_edges')
    graph = nx.Graph()
    graph.add_nodes_from(sorted(tf))
    for u,v,w in net[['tf','target','weight']].itertuples(index=False):
        if w>0:
            graph.add_edge(u,v,weight=w+graph.get_edge_data(u,v,{}).get('weight',0))
    parts = nx.community.louvain_communities(graph,seed=777) if graph.size() else [{v} for v in graph]
    rows = pd.Series({v:i for i,g in enumerate(parts,1) for v in g},name='community').to_frame()
    rows['tf_out_degree'] = net.groupby('tf').target.nunique().reindex(rows.index,fill_value=0)
    rows['target_count'] = edges.groupby('tf').target.nunique()
    rows['hub_rank'] = rows.groupby('community').tf_out_degree.rank(ascending=False,method='min')
    save(rows.rename_axis('tf').reset_index(),'tf_communities')


def screening(targets, sets, universe, save):
    rows = []
    for name,genes in sets.items():
        q = genes & universe
        for r,g in targets.items():
            hits = sorted(q & g)
            p = hypergeom.sf(len(hits)-1,len(universe),len(g),len(q)) if len(q)>1 else np.nan
            rows.append((name,r,len(genes),len(q),len(g),len(hits),','.join(hits),p))
    frame = pd.DataFrame(rows,columns='query regulon input covered targets hits genes p'.split())
    frame['q'] = bh(frame.p)
    save(frame.sort_values(['query','hits'],ascending=[True,False]),'target_screen')


def variance(a,m,save):
    # Orthogonal sequential projection, each cell weighted equally.
    y = (a-a.mean()).values
    total = (y*y).sum(0)
    data = {}
    base = np.ones((len(y),1))
    prev = total
    for name in ['condition','sample_id','cluster']:
        base = np.column_stack([base, pd.get_dummies(m[name],dtype=float)])
        err = y-base@np.linalg.lstsq(base,y,rcond=None)[0]
        ss = (err*err).sum(0)
        data[name] = (prev-ss)/np.where(total>0,total,np.nan)
        prev = ss
    data['residual'] = prev/np.where(total>0,total,np.nan)
    save(pd.DataFrame(data,index=a.columns).rename_axis('regulon').reset_index(),'variance_fraction')


def functional(a,m,targets,sets,scores,root,cfg,save):
    from scipy.io import mmread
    from scipy.stats import rankdata
    from scipy.sparse import csc_matrix
    genes = pd.Index((root/'genes.tsv').read_text().splitlines())
    ids = pd.Index((root/'cells.tsv').read_text().splitlines())
    require(genes.is_unique and ids.is_unique and set(ids)==set(a.index),'Invalid count IDs')
    x = mmread(root/'single_cell_counts.mtx').tocsc()
    require(x.shape==(len(genes),len(ids)), 'Counts orientation mismatch')
    x = x[:,ids.get_indexer(scores.index)].astype(float)
    # Deterministic top-rank proxy, ties get average rank. Ignore undetected genes.
    limit = max(1,round(len(genes)*cfg.get('rank_fraction',.05)))
    for j in range(x.shape[1]):
        vals = x.data[x.indptr[j]:x.indptr[j+1]]
        vals[:] = np.maximum(0,limit+1-rankdata(-vals))/limit
    x.eliminate_zeros()
    pairs, cols, idx = [], [], []
    for r,g in targets.items():
        for k in scores:
            rest = g-sets[k]
            valid = len(rest)>=cfg.get('min_remaining',10)
            if valid:
                ii = genes.get_indexer(sorted(rest))
                require(min(ii)>=0,'Missing target in counts')
                idx.extend(ii)
                cols.extend([len(pairs)]*len(ii))
            pairs.append((r,k,len(g),len(g-rest),len(rest),valid))
    info = pd.DataFrame(pairs,columns='regulon program size shared remaining eligible'.split())
    mat = csc_matrix((np.ones(len(idx)),(idx,cols)),shape=(len(genes),len(info)))
    ri,pi = a.columns.get_indexer(info.regulon),scores.columns.get_indexer(info.program)
    sub = m.loc[scores.index]
    proxies = (x.T@mat).tocsr()
    results = []
    for scope,mask in [('pooled',np.ones(len(sub),bool))]+[('cluster_'+k,sub.cluster==k) for k in sorted(sub.cluster.unique())]:
        for animal, cells in sub[mask].groupby('sample_id').groups.items():
            if len(cells)<cfg.get('min_association_cells',30):
                continue
            q = sub.loc[cells,cfg.get('covariates',[])].astype(float).values
            design = np.ones((len(cells),1))
            if q.size:
                require(np.isfinite(q).all(),'Missing QC covariate')
                design = np.column_stack([design,rankdata(q,axis=0)])
            inv = np.linalg.pinv(design)
            def unit(y):
                z = rankdata(y,axis=0)
                z -= design@(inv@z)
                scale = np.linalg.norm(z,axis=0)
                return z/np.where(scale>1e-6,scale,np.nan)
            prog = unit(scores.loc[cells].values)
            raw = (unit(a.loc[cells].values).T@prog)[ri,pi]
            clean = np.full(len(info),np.nan)
            loc = scores.index.get_indexer(cells)
            for i in range(0,len(info),256):
                sl = slice(i,i+256)
                values = proxies[loc,sl].toarray()
                corr = np.sum(unit(values)*prog[:,pi[sl]],axis=0)
                clean[sl] = np.where((values>0).sum(0)>=10,corr,np.nan)
            results.append(pd.DataFrame(dict(scope=scope,sample_id=animal,pair=info.index,
                                             cells=len(cells),original=raw,filtered=clean)))
    require(results,'No eligible samples for functional analysis')
    data = pd.concat(results,ignore_index=True)
    save(data.join(info,on='pair'),'association_by_sample')
    grp = data.groupby(['scope','pair'])
    out = grp.agg(n=('filtered','count'),rho=('filtered','median'),original=('original','median'))
    data['agree'] = data.filtered*grp.filtered.transform('median')>0
    out['agree'] = grp.agree.sum()
    out = out.reset_index().join(info,on='pair')
    save(out,'associations')
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--config',type=Path,required=True)
    p.add_argument('--execute',action='store_true')
    args = p.parse_args()
    c = json.loads(args.config.read_text())
    root = Path(c['core']).resolve()
    out = Path(c['output_dir']).resolve()
    require(not out.exists() and root not in out.parents,'Choose a fresh directory outside core')
    tasks = set(c['tasks'])
    require(tasks and tasks <= {'specificity','effects','modules','functional','targets','variance'},'Invalid tasks')
    files = [root/f for f in ['handoff.json','task_status.tsv','regulon_activity.tsv','regulon_targets.tsv',
                              'cell_metadata.tsv','feature_status.tsv']]
    hand = json.loads(files[0].read_text())
    state = table(files[1]).set_index('stage',verify_integrity=True)
    require((state.loc[['input_preparation','grnboost2','motif_pruning','single_cell_aucell'],'status']=='completed').all(),'Incomplete core')
    a = indexed(files[2]).astype(float)
    edges = table(files[3])
    edges['weight'] = edges.weight.astype(float)
    require(len(a.columns)==hand['regulons'] and set(a.columns)==set(edges.regulon)
            and np.isfinite(a).all().all() and (a>=0).all().all(),'Invalid AUC / regulon IDs')
    require(not edges.duplicated(['regulon','target']).any() and np.isfinite(edges.weight).all()
            and edges.groupby('regulon').tf.nunique().eq(1).all(),'Invalid edges')
    targets = edges.groupby('regulon').target.agg(set).to_dict()
    genes = table(files[5])
    universe = set(genes.loc[genes.inference_status=='retained','gene'])
    require(set(edges.target)<=universe,'Targets outside inference universe')
    files.append(Path(c['metadata']))
    m = indexed(files[-1],a.index)
    orig = indexed(files[4],a.index)
    for key in ['sample_id','condition','cluster']:
        require(m[key].str.strip().ne('').all(),'Blank '+key)
        field = c.get('core_columns',{}).get(key,key)
        if field in orig and key!='cluster':
            require(m[key].equals(orig[field]),'Inconsistent '+key)
    require('pooled' not in set(m.sample_id) and m.groupby('sample_id').condition.nunique().eq(1).all(),'Invalid sample design')
    groups = m.groupby('sample_id').condition.first()
    contrasts = c.get('contrasts',{})
    if 'effects' in tasks:
        require(contrasts,'Supply contrast coefficients')
        for name,w in contrasts.items():
            require(set(w)<=set(groups) and len(w)>=2 and all(w.values()) and np.isclose(sum(w.values()),0),'Invalid contrast '+name)
    scopes = {'all':np.ones(len(m))}
    for cl in sorted(m.cluster.unique()):
        scopes['cluster_'+cl] = (m.cluster==cl).astype(float).values
    for key,col in c.get('weight_columns',{}).items():
        w = m[col].astype(float).values
        require(key not in scopes and np.isfinite(w).all() and min(w)>=0 and max(w)>0,'Invalid weight '+key)
        scopes[key] = w
    if 'modules' in tasks:
        import networkx as nx
        require(hasattr(nx.community,'louvain_communities'),'Need NetworkX >=2.8')
    if 'targets' in tasks:
        queries = {g:{g} for g in c.get('genes',[])}
        if 'query_gmt' in c:
            files.append(Path(c['query_gmt']))
            extra = read_sets(files[-1])
            require(not queries.keys() & extra.keys(),'Duplicate query')
            queries.update(extra)
        require(queries,'Supply genes or query_gmt')
    counts = root/'_provenance/grn_input'
    if 'functional' in tasks:
        files.extend([Path(c['scores']),Path(c['program_gmt'])])
        scores = indexed(files[-2]).astype(float)
        sets = read_sets(files[-1])
        require(len(scores)>0 and len(scores.columns)>0 and set(scores.index)<=set(a.index) and set(scores)==set(sets)
                and np.isfinite(scores).all().all(),'Invalid program scores or GMT')
        require(all(g & universe for g in sets.values()),'Program gene IDs do not match')
        require(np.isfinite(m.loc[scores.index,c.get('covariates',[])].astype(float)).all().all(),'Invalid covariates')
        files.extend(counts/f for f in ['genes.tsv','cells.tsv','single_cell_counts.mtx'])
    require(all(f.is_file() for f in files),'Missing inputs')
    print('Validated',len(a),'cells,',len(groups),'samples,',len(a.columns),'regulons',sorted(tasks),flush=True)
    if not args.execute:
        return
    tables = out/'tables'
    tables.mkdir(parents=True)
    def save(df,name):
        df.to_csv(tables/(name+'.tsv'),sep='\t',index=False,float_format='%.9g',na_rep='NA')
    import scipy
    versions = dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__)
    if 'modules' in tasks:
        versions['networkx']=nx.__version__
    files.extend([Path(__file__),args.config])
    (out/'manifest.json').write_text(json.dumps(dict(config=c,versions=versions,sha256={str(f.resolve()):digest(f) for f in files}),indent=2))
    means, rows = [], []
    floor = c.get('min_cells',20)
    for key,w in scopes.items():
        weight = pd.Series(w,index=m.index)
        by = m.sample_id
        total = weight.groupby(by).sum()
        x = a.mul(w,axis=0).groupby(by).sum().div(total,axis=0)
        n = (weight>0).groupby(by).sum()
        effective = total**2/(weight**2).groupby(by).sum()
        means.append(x.assign(scope=key,condition=groups,cells=n,effective=effective,low=effective.fillna(0)<floor))
        if 'effects' in tasks:
            rows.extend(effects(x.dropna(),groups,contrasts,key,max(3,c.get('min_replicates',3))))
    summary = pd.concat(means).reset_index()
    save(summary,'sample_activity')
    if rows:
        effects_table = pd.concat(rows,ignore_index=True)
        effects_table['q'] = bh(effects_table.p)
        save(effects_table,'contrasts')
    if 'specificity' in tasks:
        specificity(a,m,save)
    if 'variance' in tasks:
        variance(a,m,save)
    if 'modules' in tasks:
        eligible = summary.scope.str.startswith('cluster_') & ~summary.low
        modules(summary.loc[eligible,a.columns],edges,save,c.get('csi_cut',.9))
    if 'targets' in tasks:
        screening(targets,queries,universe,save)
    if 'functional' in tasks:
        functional(a,m,targets,sets,scores,counts,c,save)
    (out/'RESULTS.md').write_text('# Regulon review\n\nCompleted '+', '.join(sorted(tasks))+
        f'. Analyzed {len(a)} cells from {len(groups)} samples and {len(a.columns)} regulons.\n\n'
        'See [tables](tables/) and [configuration and input hashes](manifest.json). '
        'Review low coverage before interpreting effects. Associations do not establish direct regulation.\n')
    import runpy
    base = Path(__file__).resolve().parents[1]
    helper = base / "modules/17-scrna-infer-grn/scripts/visual_delivery.py"
    if not helper.is_file(): helper=base.parents[1]/"toolkit/python/visual_delivery.py"
    if helper.is_file():
        runpy.run_path(str(helper))["supplemental"](out,"17")
    print('Completed',out)


if __name__=='__main__':
    main()
