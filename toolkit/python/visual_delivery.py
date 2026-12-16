"""Publish a small reading view of an intact _data run. Standard library only."""
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path
from urllib.parse import quote

# First matching family wins. Unclassified outputs remain visible in the index.
FAMILIES = [
 ('Overview',r'01_function_overview|qc_atlas|qc_diagnosis|score_heatmap|deg_count_summary|auc_ranking|k_selection|composition_overview'),
 ('Trajectory',r'trajectory|slingshot|trends'),
 ('Annotation',r'annotated_umap'),
 ('Clusters',r'cluster_umap|umap_clusters_by_resolution'),
 ('Resolution',r'clustree|resolution_stability'),
 ('Batch',r'umap_by_batch'),
 ('Biological_labels',r'umap_by_label'),
 ('Tradeoff',r'metric_tradeoff'),
 ('Effect_sizes',r'^effect_summary$'),
 ('Regulons',r'^0[123]_(clusters|samples|programs)$'),
 ('Markers',r'marker_dotplot|top_marker|marker_overview'),
 ('Volcano',r'volcano'),
 ('Expression',r'top_de_heatmap|02_function_dynamics|sample_expression|group_heatmap|sample_composition|proportions_by_condition'),
 ('Core_genes',r'03_core_genes'),
 ('PCA',r'pseudobulk_pca|pca_diagnostic|_elbow'),
 ('Enrichment',r'enrichment_dotplot_overview|enrichment_ora_overview'),
 ('Activity',r'usage_sample_heatmap|regulon_activity|umap_activity|target_gene_feature|composition_dotplot|subsample_auc|usage_embedding'),
 ('Diagnostics',r'umap_diagnostics|batch|mixing|cell_type_proportions|inference_unit_sizes|cluster_sample|sample_highlights|embedding_diagnostic'),
 ('QC_supplement',r'qc_supplement'),
 ('MA_plot',r'^ma_plot$'),
 ('Composition',r'composition_heatmap|composition_counts|sample_proportion'),
 ('Gene_distribution',r'target_gene_dotplot|target_gene_violinplot'),
 ('GSEA',r'gsea_nes_'),
 ('ORA',r'enrichment_dotplot_.+_ora'),
]
TITLES=['输入核验','质控指标','质控审阅','过滤结果','批次评估','预处理与聚类','标志基因','细胞注释','细胞子集','功能评分','差异表达','通路富集','差异丰度','细胞组成','基因表达','表达程序','调控网络','扰动优先级']
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def write(path,data):
    with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:
        f.write(data)
        os.fchmod(f.fileno(),0o644)
    os.replace(f.name,path)
def safe(path,root):
    return path.resolve()==path and root in path.parents and path.is_file() and path.stat().st_size>0
def gather(data,delivery):
    if delivery is None:
        names=[str(p.relative_to(data)) for p in data.rglob('*') if p.suffix.lower() in ('.pdf','.png','.svg','.jpg','.jpeg')]
    else:
        names=delivery['current_files']
    return sorted({name for name in names if not Path(name).is_absolute() and '..' not in Path(name).parts
        and not any(v.startswith(('.','_provenance','00_')) for v in Path(name).parts)
        and Path(name).suffix.lower() in ('.pdf','.png','.svg','.jpg','.jpeg') and safe(data/name,data)})
def highlights(data,names,skill):
    """Display only counts already supported by the task tables."""
    import csv
    from collections import Counter
    def rows(name):
        if name in names and safe(data/name,data):
            with (data/name).open(encoding='utf-8',newline='') as f:
                yield from csv.DictReader(f,delimiter='\t')
    info=[]
    tasks=list(rows('task_status.tsv'))
    if any(r.get('low_replication_warning','').lower()=='true' for r in tasks):
        info+=['','**生物学重复数偏少，相关比较仅作探索性解读。**']
    incomplete=Counter(r.get('status') for r in tasks if r.get('status') not in ('completed','success','ok',None))
    if incomplete:info+=['','请核对任务状态。'+'、'.join(f'{k} × {v}' for k,v in incomplete.items())]
    if skill.startswith('12'):
        skipped=Counter(r.get('status') for f in names if f.endswith('/enrichment_status.tsv') for r in rows(f) if r.get('status') not in ('completed',None))
        if skipped:info+=['','分库检验中有未产生结果的任务。'+'、'.join(f'{k} × {v}' for k,v in skipped.items())]
    if skill.startswith('18') and 'interpretation.json' in names and safe(data/'interpretation.json',data):
        interp=json.loads((data/'interpretation.json').read_text())
        if interp.get('cv_unit')=='cell':
            info+=['','**采用细胞级交叉验证。AUC 不能证明模型可推广到未见过的动物。**']
    if skill.startswith(('01-','09-')):
        table='cell_metadata.tsv' if skill.startswith('01-') else 'subset_metadata.tsv'
        if table in names:
            info.append('细胞记录数 {:,}。'.format(sum(1 for _ in rows(table))))
    if skill.startswith('04-'):
        samples=list(rows('filter_summary_by_sample.tsv'))
        if samples and {'n_input','n_retained'} <= samples[0].keys():
            info.append('输入 {:,} 个细胞，保留 {:,} 个。'.format(*[sum(int(r[k]) for r in samples) for k in ('n_input','n_retained')]))
    if skill.startswith('11-'):
        counts={}
        for r in rows('all_comparisons.tsv'):
            if 'significance' not in r:break
            key=(r.get('population',''),r.get('comparison_id',''))
            counts.setdefault(key,Counter())[r['significance']]+=1
        if counts:
            info+=['','| 群体 | 比较 | 上调 | 下调 |','|---|---|---:|---:|']
            for (a,b),v in counts.items():
                info.append('| {} | {} | {} | {} |'.format(a.replace('|','/'),b.replace('|','/'),v['Up'],v['Down']))
    if skill.startswith('12'):
        counts={}
        for r in rows('enrichment_all_comparisons.tsv'):
            if r.get('method')!='GSEA':continue
            try:
                q=float(r['p.adjust'])
                nes=float(r['NES'])
            except (KeyError,ValueError):continue
            if not (0<=q<=1):continue
            key=(r.get('population',''),r.get('comparison_id',''),r.get('database',''))
            v=counts.setdefault(key,[0,0,0])
            v[0]+=1
            if q<=.05 and nes:v[1 if nes>0 else 2]+=1
        if counts:
            info+=['','GSEA 按分库 FDR ≤ 0.05 汇总。分母仅含有有效校正值的条目。','',
                   '| 群体 | 比较 | 数据库 | 条目数 | 正向 | 负向 |','|---|---|---|---:|---:|---:|']
            for k,v in counts.items():
                info.append('| '+' | '.join(str(t).replace('|','/') for t in [*k,*v])+' |')
    return info

def matrix_book(data,names,tmp):
    script=Path(__file__).resolve().with_name('analysis_matrix.R')
    if not script.exists():script=script.parent.parent/'R'/script.name
    if not script.exists():return
    paths=[n for n in names if n.endswith(('all_genes.tsv','pseudobulk_data.rds','all_comparisons.tsv','review_sample_cluster_counts.tsv','representative_pathways.tsv','leading_edge_genes.tsv')) and '\n' not in n and safe(data/n,data)]
    if not paths:return
    listing=tmp/'inputs'
    listing.write_text('\n'.join(paths)+'\n')
    pages=tmp/'pages'
    subprocess.run(['Rscript','--vanilla',str(script),str(data),str(listing),str(tmp),str(pages)],check=True,timeout=150)
    if not pages.exists():return
    src=[tmp/name for name in pages.read_text().splitlines()]
    if len(src)==1:return src[0].read_bytes()
    book=tmp/'matrix.pdf'
    subprocess.run(['gs','-q','-dBATCH','-dNOPAUSE','-dSAFER','-dAutoRotatePages=/None','-sDEVICE=pdfwrite','-sOutputFile='+str(book),'-f',*map(str,src)],check=True,timeout=120)
    return book.read_bytes()


def publish(folder,skill,delivery=None,compact=False):
    folder=Path(folder).absolute()
    if folder.name!='_data':
        # Existing configs keep their flat layout and receive the replacement matrix.
        if delivery and skill[:2] in ('06','11','12') and not delivery.get('exit_status',0):
            target=folder/'00_Matrix.pdf'
            record=folder/'_provenance'/'matrix.sha256'
            if folder.is_symlink() or record.parent.is_symlink() or record.is_symlink() or target.is_symlink():
                raise ValueError('Refusing linked matrix output')
            if record.exists() and (not record.is_file() or record.stat().st_nlink!=1):
                raise ValueError('Unsafe matrix ownership record')
            if target.exists() and (not target.is_file() or target.stat().st_nlink!=1 or
                                    not record.exists() or record.read_text().strip()!=sha(target)):
                raise ValueError('Existing matrix has no matching ownership hash. Use a fresh output directory.')
            record.parent.mkdir(exist_ok=True)
            if target.exists():
                archive=Path(tempfile.mkdtemp(dir=record.parent,prefix='previous-matrix-'))
                target.rename(archive/target.name)
            with tempfile.TemporaryDirectory() as temp:
                matrix=matrix_book(folder.resolve(),sorted(delivery['current_files']),Path(temp))
                if matrix:
                    with target.open('xb') as f:f.write(matrix)
                    write(record,(sha(target)+'\n').encode())
                    return [target.name]
        return
    if folder.is_symlink():raise ValueError('Refusing symlinked _data')
    data=folder.resolve()
    root=data.parent
    if delivery is not None and delivery.get('exit_status',0):return
    if delivery is not None:
        delivery=dict(delivery)
        delivery['current_files']=list(set(delivery['current_files']) | (set(delivery.get('retained_stage_files',[]))-set(delivery.get('legacy_unverified_files',[]))))
    files=gather(data,delivery)
    if compact:
        files=sorted(set(files+[str(p.relative_to(data)) for p in (data/'compact/figures').glob('*.pdf') if safe(p,data)]))
    def order(name):
        for i,(label,pattern) in enumerate(FAMILIES):
            if re.search(pattern,Path(name).stem,re.I):return i,label
        return len(FAMILIES),'Other'
    groups={}
    for name in sorted(files,key=lambda name:(order(name),name)):
        groups.setdefault(order(name)[1],[]).append(name)
    manifest=root/'.visual.json'
    if manifest.is_symlink():raise ValueError('Unsafe visual manifest')
    old=json.loads(manifest.read_text()) if manifest.exists() else {}
    if old and old.get('format')!='scrna-visual-v1':raise ValueError('Unmanaged visual manifest')
    previous=old.get('hashes',{})
    # Up to four primary panels, plus a complete supplement. No inferred primary contrast.
    books={};extra=[]
    if compact or any('01_function_overview' in n for n in files):
        # Keep the cross-database compact report first; retain each single-database plot.
        primary=['Overview','Expression','Core_genes']
        groups={**{k:groups[k] for k in primary if k in groups}, **{k:v for k,v in groups.items() if k not in primary}}
    if len(groups)>1:
        secondary={'Volcano','MA_plot','GSEA','ORA','Enrichment'}
        groups=dict(sorted(groups.items(),key=lambda item: (item[0] in secondary, item[0] not in ('Composition','Gene_distribution','Effect_sizes','PCA','Core_genes','Markers','Overview'))))
        if compact:groups=dict(sorted(groups.items(),key=lambda item: primary.index(item[0]) if item[0] in primary else 4))
    for label,paths in groups.items():
        if label in ('Volcano','MA_plot','GSEA','ORA','Enrichment') and len(groups)>1:
            extra.extend(paths)
            continue
        if len(books)<4 and (label!='Other' or len(paths)<=4):
            if label=='Other':
                for path in paths:
                    if len(books)<4:books[re.sub(r'[^a-zA-Z0-9_-]','_',Path(path).stem)[:55]+'_'+str(len(books)+1)]=[path]
                    else:extra.append(path)
            else:books[label]=paths
        else:extra.extend(paths)
    if extra:books['Supplement']=extra
    title=TITLES[int(skill[:2])-1] if skill[:2].isdigit() and 1<=int(skill[:2])<=18 else '轨迹分析'
    state=(delivery or {}).get('status','completed')
    lines=['# '+title+' · '+root.name,'',f'运行状态 `{state}`　原图 {len(files)} 份。']
    for name,text in [('RESULTS.md','完整报告与限制'),('compact/RESULTS.md','富集解读'),('task_status.tsv','任务状态'),('00_导航.html','图表导航'),('00_关键图.pdf','原关键图合订本')]:
        if safe(data/name,data):lines.append(f'[{text}](_data/{quote(name)})')
    if delivery is not None:
        for run in delivery.get('runs',[]):
            lines+=['',f'#### {run}']
            if safe(data/run/'RESULTS.md',data):
                lines.append(f'[分项报告](_data/{quote(run)}/RESULTS.md)')
            local=[n[len(run)+1:] for n in delivery['current_files'] if n.startswith(run+'/')]
            lines+=highlights(data/run,local,skill)
        try:
            lines+=highlights(data,delivery['current_files'],skill)
        except (OSError,ValueError) as exc:
            lines.append('请核对详细统计表。')
            print('Summary unavailable:',exc)
    if (delivery or {}).get('legacy_unverified_files'):lines.extend(['','旧版未核实文件仅保留在计算目录中。'])
    if state!='completed':lines.extend(['','**请先核对完整报告中的未完成任务或待确认事项。**'])
    output={};mapping={}
    with tempfile.TemporaryDirectory() as temp:
        if (delivery or compact or (data/"tables/representative_pathways.tsv").is_file()) and skill[:2] in ('06','11','12'):
            try:
                names=sorted((delivery or {}).get('current_files',[]))
                if compact or not delivery:
                    names.extend(str(p.relative_to(data)) for p in (data/'compact' if compact else data).glob('tables/*.tsv'))
                if delivery and delivery.get('runs'):
                    names.sort(key=lambda p:delivery['runs'].index(p.split('/')[0]))
                matrix=matrix_book(data,names,Path(temp))
                if matrix:
                    output['00_Matrix.pdf']=matrix
                    lines[2]=f'运行状态 `{state}`　综合矩阵 1 份，其他原图 {len(files)} 份。'
                    lines[2:2]=['[优先看综合矩阵](00_Matrix.pdf)','']
            except (OSError,subprocess.SubprocessError,ValueError) as e:
                lines+=['矩阵未生成，原始图表仍可查看。']
                print('Matrix warning:',e)
        for i,(family,paths) in enumerate(books.items(),1):
            paths=sorted(paths,key=lambda p:('heatmap' not in p.lower() and 'dotplot' not in p.lower(),p))
            stem=f'{i:02}_{family}'
            if len(paths)==1:
                dest=stem+Path(paths[0]).suffix
                output[dest]=data/paths[0]
            elif shutil.which('gs') and all(p.endswith('.pdf') for p in paths):
                dest=stem+'.pdf'
                tmp=Path(temp)/dest
                try:
                    # Bookmarks name the comparison even when original panels have identical titles.
                    # Use UTF-16BE hex strings so file names are never evaluated as PostScript.
                    cmd=['gs','-q','-dSAFER','-dBATCH','-dNOPAUSE','-dAutoRotatePages=/None',
                         '-sDEVICE=pdfwrite','-sOutputFile='+str(tmp)]
                    for rel in paths:
                        title_hex='FEFF'+rel.encode('utf-16-be').hex()
                        mark='[ /Title <'+title_hex+'> /Page currentpagedevice /PageCount get 1 add /OUT pdfmark'
                        cmd.extend(['-c',mark,'-f',str(data/rel),'-c','(VIEW-PAGES ) print currentpagedevice /PageCount get =='])
                    res=subprocess.run(cmd,check=True,timeout=180,stdout=subprocess.PIPE)
                    ends=[int(n) for n in re.findall(rb'VIEW-PAGES (\d+)',res.stdout)]
                    if len(ends)!=len(paths) or any(a>=b for a,b in zip([0]+ends,ends)):
                        raise OSError('One or more panels could not be combined')
                    if tmp.stat().st_size:output[dest]=tmp
                except (OSError,subprocess.SubprocessError) as exc:
                    print('Original files linked separately:',exc)
            else:dest=None
            if dest not in output:
                for j,p in enumerate(paths,1):output[f'{stem}_{j:02}'+Path(p).suffix]=data/p
            mapping[stem]=paths
            lines+=['','### '+stem.replace('_',' '),'']
            if dest in output:lines.append(f'[打开图册]({dest})' if len(paths)>1 else f'[打开图片]({dest})')
            if len(paths)>1:lines+=['','<details><summary>按合订顺序查看全部原图与比较名称</summary>','']
            lines += [f'- [{j}. {p}](_data/{quote(p)})' for j,p in enumerate(paths,1)]
            if len(paths)>1:lines+=['','</details>']
        # Read temporary books before closing the workspace.
        for name,p in list(output.items()):
            if isinstance(p,Path) and p.parent==Path(temp):output[name]=p.read_bytes()
    if not files and '00_Matrix.pdf' not in output:
        note='本阶段交付表格或分析对象，详见完整报告。' if skill[:2] in ('01','04','09') else '本次没有可展示的图。请核对数据和运行状态。'
        lines.extend(['',note])
    lines+=['','[全部计算结果](_data/)','']
    output['RESULTS.md']=('\n'.join(lines)).encode()
    for name in set(previous)|set(output):
        path=root/name
        if Path(name).name!=name or name in ('.','..','.visual.json') or path.is_symlink() or (path.exists() and (not path.is_file() or path.stat().st_nlink!=1 or previous.get(name)!=sha(path))):
            raise ValueError('Unmanaged or changed result, preserved '+str(path))
    # Keep obsolete presentation copies when a stage is re-rendered with fewer panels.
    obsolete=set(previous)-set(output)
    if obsolete:
        archive=Path(tempfile.mkdtemp(dir=data,prefix='.previous-view-'))
        for name in obsolete:
            if (root/name).exists():(root/name).rename(archive/name)
    for name,p in output.items():write(root/name,p if isinstance(p,bytes) else p.read_bytes())
    write(manifest,json.dumps(dict(format='scrna-visual-v1',skill=skill,run=(delivery or {}).get('run_id'),families=mapping,hashes={k:sha(root/k) for k in output}),ensure_ascii=False,indent=2).encode())
    print('Visual report:',root/'RESULTS.md')
    return list(output)

def supplemental(folder,skill):
    """Review-only entry points have no base registry of their own."""
    p=Path(folder)
    if p.name=='_data':return publish(p,skill)
    if p.name=='compact' and p.parent.name=='_data':
        source=p.parent/'_provenance/result_delivery.json'
        if source.is_file():return publish(p.parent,skill,json.loads(source.read_text()),compact=True)


def combine(folder, runs):
    """Combine declared runs of one stage; preserve each comparison and its own report."""
    data = Path(folder).resolve(strict=True)
    if data.name != '_data' or len(set(runs)) != len(runs) or not runs:
        raise ValueError('Choose distinct runs inside a single stage/_data')
    registries = []
    names = []
    for name in runs:
        src = data / name
        if not name or Path(name).name != name or name in ('.', '..') or src.is_symlink():
            raise ValueError('Expected a run name, not a path')
        registry = src / '_provenance/result_delivery.json'
        if not safe(registry, data):
            raise ValueError('Missing result registry for ' + name)
        rec = json.loads(registry.read_text())
        if rec.get('exit_status') != 0:
            raise ValueError('Review failed run before combining ' + name)
        registries.append(rec)
        selected = set(rec['current_files'])
        selected.update(set(rec.get('retained_stage_files', [])) - set(rec.get('legacy_unverified_files', [])))
        selected.update(str(p.relative_to(src)) for p in (src/'compact/figures').glob('*.pdf'))
        names.extend(name+'/'+p for p in selected if '..' not in Path(p).parts and not Path(p).is_absolute())
    skills = {r['skill'] for r in registries}
    if len(skills)!=1:
        raise ValueError('Use separate summaries for different analysis stages')
    state = 'completed' if all(r['status']=='completed' for r in registries) else 'partial'
    return publish(data, skills.pop(), dict(current_files=names, status=state, runs=runs))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('--runs',nargs='+',help='Named independent runs of the same module under this _data folder')
    parser.add_argument('--standalone',help='Review-only outputs without a registry')
    args=parser.parse_args()
    if args.data.name!='_data':parser.error('Expected a dedicated stage/_data directory')
    if args.runs:combine(args.data,args.runs)
    elif args.standalone:supplemental(args.data,args.standalone)
    else:
        reg=json.loads((args.data/'_provenance/result_delivery.json').read_text())
        publish(args.data,reg['skill'],reg,compact=(args.data/'compact/RESULTS.md').is_file())
