"""Deterministic table review. All comparisons retain their original test statistics."""
import argparse, hashlib, json, re, sys, textwrap
from pathlib import Path
from collections import defaultdict, Counter
from functools import lru_cache
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt, font_manager as fm
from matplotlib.patches import Rectangle

def sha(p):
    with open(p,'rb') as h:
        return hashlib.sha256(h.read()).hexdigest()
def canon(s):
    return re.sub('[^A-Z0-9]+','_',str(s).upper()).strip('_')
def family(s):
    for name,pattern in [
        ('免疫炎症','INTERFERON|IMMUN|ANTIGEN|INFLAM|CYTOKINE|LEUKOCYTE|ALLOGRAFT|TNFA|COMPLEMENT|VIRUS|DEFENSE|LYMPHOCYTE|INTERLEUKIN'),
        ('翻译与 RNA','TRANSLAT|RIBOSOM|RNA_|RRNA|MRNA|RNP_|NONSENSE_MEDIATED'),
        ('代谢与能量','METABOL|OXIDATIVE_PHOSPHORYLATION|MITOCHON|GLYCOLY|FATTY_ACID|LIPID|ADIPOGEN|CHOLESTEROL|PEROXISOM'),
        ('血管与屏障','ANGIOGEN|VASCUL|VESSEL|ENDOTHEL|JUNCTION|VASODIL'),
        ('应激与损伤','HYPOX|STRESS|P53|APOPTOS|DNA_REPAIR|UNFOLDED|REACTIVE_OXYGEN'),
        ('生长与修复','SPINDLE|CYCLE|MITOTIC|G2M|MYC_|PROLIFER|E2F|MTOR'),
        ('结构与基质','MATRIX|MYOGEN|COLLAGEN|ADHESION|MESENCHYMAL|MUSCLE|ACTIN')]:
        if re.search(pattern,s):return name
    return '其他'
def graph(path):
    parents=defaultdict(list); names=defaultdict(set)
    if path:
        for r in pd.read_table(path,dtype=str).itertuples():
            names[canon(r.term)].add(r.id)
            if r.relation in ('isa','part of') and pd.notna(r.parent):
                parents[r.id].append((r.parent,.8 if r.relation=='isa' else .6))
    @lru_cache(None)
    def ancestors(i):
        result={i:1.}
        for j,w in parents[i]:
            for a,v in ancestors(j).items():result[a]=max(result.get(a,0),w*v)
        return result
    def resolve(i):
        if i.startswith('GO:') and i in parents:return i
        ids=names.get((i[5:] if i.startswith('GOBP_') else i),set())
        return next(iter(ids)) if len(ids)==1 else ''
    def wang(i,j):
        if not i or not j:return np.nan
        a,b=ancestors(i),ancestors(j)
        return sum(a[k]+b[k] for k in sorted(a.keys()&b.keys()))/(sum(a.values())+sum(b.values()))
    return resolve,wang

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--config',required=True);ap.add_argument('--execute',action='store_true')
    args=ap.parse_args()
    cfg=json.loads(Path(args.config).read_text())
    c=cfg.get('compact',{})
    src=Path(cfg['output_dir'])
    dest=Path(c.get('out',src/'compact'))
    if dest.exists() and any(dest.iterdir()):raise ValueError(f'Use a fresh output folder: {dest}')
    files=[Path(args.config)]
    def source(p):
        p=Path(p)
        if not p.is_file():raise ValueError(f'Missing input {p}')
        files.append(p);return p
    def read(p):return pd.read_table(source(p),dtype=str,keep_default_na=False)
    x=read(c.get('table',src/'enrichment_all_comparisons.tsv'))
    if 'task_id' not in x:x['task_id']=x.population+'__'+x.comparison_id
    pop=c.get('population')
    if not pop:
        if x.population.nunique()!=1:raise ValueError('Choose compact.population for multiple populations')
        pop=x.population.iloc[0]
    f=x[(x.population==pop)&(x.method=='GSEA')].copy()
    if f.empty:raise ValueError('No GSEA rows for chosen population. Retain ORA separately.')
    order=c.get('comparisons',list(f.comparison_id.unique()))
    f=f[f.comparison_id.isin(order)].copy()
    if not len(order) or len(set(order))!=len(order) or not len(f):raise ValueError('Check comparisons')
    if f.groupby('comparison_id').task_id.nunique().max()>1:raise ValueError('Ambiguous task IDs. Supply one source per comparison.')
    f['key']=f.database+':'+f.ID
    if f.duplicated(['key','comparison_id']).any():raise ValueError('Duplicate terms in comparison')
    if 'core_enrichment' not in f:f['core_enrichment']=''
    for k in ['NES','p.adjust']:f[k]=pd.to_numeric(f[k],errors='coerce')
    valid=np.isfinite(f.NES)&f['p.adjust'].between(0,1)
    f.loc[~valid,['NES','p.adjust']]=np.nan
    cutoff=float(c.get('fdr',.05))
    if not 0<cutoff<=1:raise ValueError('Invalid FDR')
    q=f.pivot(index='key',columns='comparison_id',values='p.adjust').reindex(columns=order)
    nes=f.pivot(index='key',columns='comparison_id',values='NES').reindex(columns=order)
    desc=f.drop_duplicates('key').set_index('key')
    focus=c.get('focus',{})
    if len(focus)>8:raise ValueError('Keep at most 8 focus terms')
    if any(':' not in k for k in focus):raise ValueError('Use DATABASE:ID')
    graph_path=c.get('go_graph')
    resolve,wang=graph(source(graph_path) if graph_path else None)
    terms=q.index[(q<=cutoff).any(axis=1)]
    core=defaultdict(dict)
    for key,comp,val in f[['key','comparison_id','core_enrichment']].itertuples(index=False,name=None):
        if val and val!='NA':core[key][comp]=set(val.split('/'))
    db=lambda k:k.split(':',1)[0]
    ident=lambda k:k.split(':',1)[1]
    go={k:resolve(ident(k)) if db(k)=='GO_BP' else '' for k in terms}
    def theme(k):return c.get('themes',{}).get(k,family(canon(desc.at[k,'Description'])))
    mins=q.min(axis=1).to_dict();hits_n=q.le(cutoff).sum(axis=1).to_dict()
    def rank(k):return (mins[k],-hits_n[k],k)
    reps=defaultdict(list);audit=[]
    good={i:set(t for t in core[i] if q.at[i,t]<=cutoff) for i in terms}
    signs={(i,t):nes.at[i,t]>0 for i in terms for t in good[i]}
    for k in sorted(terms,key=rank):
        target=k;sim=np.nan;jac=np.nan
        for other in reps[db(k)]:
            shared=good[k]&good[other]
            pairs=[(core[k][t],core[other][t]) for t in sorted(shared)
                   if signs[k,t]==signs[other,t] and nes.at[k,t]*nes.at[other,t]>0]
            if not pairs:continue
            j=float(np.median([len(a&b)/len(a|b) for a,b in pairs]))
            w=wang(go[k],go[other])
            if w>=c.get('wang',.7) or j>=c.get('jaccard',.5):
                target=other;sim=w;jac=j;break
        if target==k:reps[db(k)].append(k)
        audit.append([k,go[k],theme(k),target,sim,jac,q.loc[k].min()])
    pool=sorted(sum(reps.values(),[]),key=lambda k:({'HALLMARK':0,'REACTOME':1,'GO_BP':2}.get(db(k),3),rank(k)))
    sel=[];counts=Counter();dbc=Counter()
    for limit in (1,2,3):
        for k in pool:
            if len(sel)>=c.get('limit',16):break
            if k in focus or k in sel or counts[theme(k)]>=limit or dbc[db(k)]>=c.get('db_cap',8):continue
            sel.append(k);counts[theme(k)]+=1;dbc[db(k)]+=1
    sel.sort(key=lambda k:(theme(k),rank(k)))
    a=pd.DataFrame(audit,columns=['key','GO_ID','theme','representative','Wang','Jaccard','min_FDR'])
    a['display']=a.key.isin(sel+list(focus))
    print(f'{pop}: {len(terms)} significant terms, {len(pool)} modules, {len(sel)} discovery rows, {len(focus)} focus rows')

    opt=c.get('animals')
    if opt:
        for p in [opt['counts'],*opt['gmt'].values()]:source(p)
    for p in c.get('programs',[]):source(p)
    if not args.execute:return
    for sub in ('figures','tables','provenance','supplement'):(dest/sub).mkdir(parents=True,exist_ok=True)
    def save(df,name):df.to_csv(dest/'tables'/name,sep='\t',index=False)
    save(a,'functional_modules.tsv')
    x[x.method=='ORA'].to_csv(dest/'supplement/ora.tsv.gz',index=False,sep='\t')
    x[x.method=='GSEA'].to_csv(dest/'supplement/gsea.tsv.gz',index=False,sep='\t')
    fonts=['DejaVu Sans']
    if c.get('font'):
        fm.fontManager.addfont(c['font'])
        fonts.insert(0,fm.FontProperties(fname=c['font']).get_name())
    ink='#182833';teal='#006d75';gray='#506372'
    mpl.rcParams.update({'font.family':fonts,'font.size':10,'text.color':ink,'axes.unicode_minus':True,'pdf.fonttype':42,'ps.fonttype':42})
    def label(k):
        if k in focus:return focus[k]
        if k in c.get('labels',{}):return c['labels'][k]
        return re.sub('^(HALLMARK|REACTOME|GOBP)_','',desc.at[k,'Description']).replace('_',' ').capitalize()
    def display(k):
        if k in c.get('figure_labels',{}):return c['figure_labels'][k]
        raw=desc.at[k,'Description'] if k in desc.index else ident(k)
        name=re.sub('^(HALLMARK|REACTOME|GOBP)_','',raw).replace('_',' ')
        if name.isupper():
            name=name.capitalize()
            for tok in ('RNA','DNA','HSP90','TNFA','NFKB','ATP','IFN','VEGF','MTOR','MYC','P53','ER'):
                name=re.sub(r'\b'+tok+r'\b',tok,name,flags=re.I)
        return name
    def page(title,sub,num,size):
        fig=plt.figure(figsize=size)
        fig.text(.045,.951,c.get('figure_title',pop),color=teal,fontsize=10,weight='bold')
        fig.text(.045,.898,title,fontsize=18,weight='bold')
        fig.text(.045,.86,sub,fontsize=10,color=gray)
        return fig
    def scale(fig,loc,lim,title):
        ax=fig.add_axes(loc)
        bar=fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-lim,lim),cmap='RdBu_r'),
                         cax=ax,orientation='horizontal',ticks=[-lim,0,lim])
        bar.outline.set_visible(False)
        ax.tick_params(length=2,labelsize=8,pad=2)
        ax.set_title(title,fontsize=9,pad=5)
    def finish(fig,name):
        fig.savefig(dest/'figures'/name);plt.close(fig)
    def heat(ax,values,ps,xt,limit=3):
        ax.imshow(values,aspect='auto',cmap='RdBu_r',vmin=-limit,vmax=limit)
        ax.set_xticks(range(len(xt)),xt,fontsize=9);ax.xaxis.tick_top()
        ax.tick_params(length=0,pad=6);ax.set_yticks([]);ax.spines[:].set_visible(False)
        for (i,j),v in np.ndenumerate(values):
            ax.add_patch(Rectangle((j-.5,i-.5),1,1,fill=False,edgecolor='white',lw=1.2))
            msg='—' if not np.isfinite(v) else f'{v:+.1f}'+('*' if ps[i,j]<=cutoff and limit!=6 else '')
            ax.text(j,i,msg,ha='center',va='center',fontsize=9,color='white' if abs(v)>limit*.57 else ink)
    keys=sel+list(focus)
    labels=[c.get('columns',{}).get(t,t) for t in order]
    shown=[]
    for k in keys:
        for t in order:
            shown.append([k,label(k),'focus' if k in focus else theme(k),t,nes[t].get(k),q[t].get(k)])
    save(pd.DataFrame(shown,columns=['key','label','theme','comparison','NES','FDR']),'representative_pathways.tsv')
    if keys:
        fig=page('Gene set enrichment across contrasts',c.get('overview_note','Representative gene sets and prespecified pathways'),'01',(max(13,7+len(order)*1.14),max(9,len(keys)*.49)))
        ax=fig.add_axes([.548,.124,.41,.656])
        heat(ax,nes.reindex(keys).values,q.reindex(keys).values,labels)
        titles={'代谢与能量':'Metabolism','免疫炎症':'Immunity','其他':'Other','凝血与止血':'Hemostasis','应激与损伤':'Stress response','生长与修复':'Growth & repair','结构与基质':'Structure & ECM','翻译与 RNA':'Translation & RNA','血管与屏障':'Vascular biology'}
        last=None
        for i,k in enumerate(keys):
            th='Selected pathways' if k in focus else theme(k)
            y=.78-(i+.5)*.656/len(keys)
            if th!=last:
                fig.text(.045,y,titles.get(th,th),va='center',color=teal,fontsize=8.5,weight='bold')
                if i:ax.axhline(i-.5,color=teal if k in focus else '#9caeb7',lw=1.15)
            last=th
            fig.text(.181,y,{'HALLMARK':'H','GO_BP':'BP','REACTOME':'R'}.get(db(k),db(k)),va='center',fontsize=8,color=gray)
            fig.text(.21,y,textwrap.fill(display(k),width=60,max_lines=2,placeholder='…'),va='center',fontsize=8.6)
        for pos,name in [(.045,'Theme'),(.18,'Set'),(.21,'Pathway')]:fig.text(pos,.793,name,fontsize=9,weight='bold')
        fig.text(.045,.068,f'*  FDR ≤ {cutoff} within each collection and contrast.     —  No estimate.',fontsize=9)
        fig.text(.045,.035,'H   Hallmark      R   Reactome      BP   GO Biological Process',fontsize=9,color=gray)
        scale(fig,[.735,.058,.218,.012],3,'Normalized enrichment score (NES)')
        finish(fig,'01_function_overview.pdf')
    notes=[]
    if not valid.all():notes.append(f'{(~valid).sum()} 条记录的 NES 或 FDR 不可用，图中留空，完整表保留原值。')
    if not len(terms):notes.append('没有达到阈值的可用 GSEA 条目。')
    for t in order:
        if nes[t].isna().all():notes.append('没有可用结果的比较 '+t)
    for k in focus:
        if k not in nes.index or nes.loc[k].isna().all():notes.append('没有可用结果的指定通路 '+k)
    if opt:
        groups=opt['groups'];samples=sum(groups.values(),[])
        assert len(samples)==len(set(samples)) and all(groups.values()) and len(samples)>=3
        raw=read(opt['counts']).set_index('gene')[samples].astype(float)
        assert raw.index.is_unique and np.isfinite(raw.values).all() and raw.min().min()>=0
        raw=raw.loc[~raw.index.str.contains(opt.get('exclude','(?!)'),regex=True)]
        assert raw.sum().min()>0
        expr=np.log1p(raw.div(raw.sum())*10000)
        expr=expr.loc[((raw>0).sum(1)>=max(2,len(samples)//2))&(expr.std(axis=1)>0)]
        zz=expr.sub(expr.mean(1),axis=0).div(expr.std(axis=1),axis=0)
        gs={}
        for d,p in opt['gmt'].items():
            for line in Path(p).read_text().splitlines():
                name,_,*genes=line.split('\t')
                gs[d+':'+name]=set(genes)
        chosen=opt.get('terms',sel[:6])
        assert len(chosen)<=6
        scores=[];members=[];panels=[]
        for k in chosen:
            if k not in gs:raise ValueError('Missing GMT term '+k)
            keep=sorted(gs[k]&set(zz.index))
            members.append([k,len(gs[k]),len(keep),','.join(keep)])
            if len(keep)<opt.get('min_genes',5):
                notes.append('评分覆盖不足，跳过 '+k);continue
            score=zz.loc[keep].mean()
            panels.append((k,score,len(keep)))
            for group,ids in groups.items():
                for sample in ids:scores.append([k,sample,group,score[sample]])
        save(pd.DataFrame(scores,columns=['key','sample','group','score']),'animal_scores.tsv')
        save(pd.DataFrame(members,columns=['key','size','used','genes']),'score_members.tsv')
        if panels:
            fig=page('Gene set expression by group',c.get('animal_note','Points denote independent samples. Horizontal bars denote group means.'),'02',(12.8,8.2))
            for i,(k,score,n) in enumerate(panels):
                ax=fig.add_axes([.077+i%3*.318,.532-i//3*.363,.259,.245])
                ref=opt.get('reference_groups',0)
                if ref:ax.axvspan(-.45,ref-.55,color='#eef2f5')
                means=[score[g].mean() for g in groups.values()]
                ax.plot(range(ref,len(groups)),means[ref:],color=teal,lw=1.6)
                for j,g in enumerate(groups.values()):
                    col=gray if j<ref else teal
                    ax.plot([j-.19,j+.19],[means[j]]*2,color=col,lw=2)
                    ax.scatter(j+(np.linspace(-.105,.105,len(g)) if len(g)>1 else np.array([0.])),score[g],s=26,color=col,zorder=4)
                ax.axhline(0,color='#b7c4cc',lw=.7)
                ax.set_xticks(range(len(groups)),[opt.get('labels',{}).get(g,g) for g in groups],fontsize=9)
                ax.tick_params(length=0,labelsize=9,colors=gray)
                ax.set_title(chr(65+i)+'   '+textwrap.fill(display(k),width=37,max_lines=2,placeholder='…',subsequent_indent='     '),loc='left',pad=10,fontsize=10,color=ink,weight='bold')
                ax.text(.97,.95,f'{n} genes',ha='right',va='top',transform=ax.transAxes,fontsize=8,color=gray)
                ax.margins(y=.24)
                if i%3==0:ax.set_ylabel('Mean expression z-score',fontsize=9,color=ink)
                ax.spines[:].set_visible(False)
                ax.grid(axis='y',color='#e2e9ed');ax.set_axisbelow(True)
            fig.text(.045,.067,'Scores are means of gene-wise z-scores across samples after log1p normalization to 10,000 counts. Axis ranges differ across panels.',fontsize=9,color=gray)
            finish(fig,'02_function_dynamics.pdf')
    else:notes.append('没有逐动物计数与对应基因集，省略动态图。')
    comp=c.get('core_comparison',order[0])
    subset=f[f.comparison_id==comp]
    if len(subset):
        task=subset.task_id.iloc[0]
        folder=src/'comparisons'/task
        mp=folder/'enrichment/gene_id_mapping.tsv'
        de=folder/'standardized_input_table.tsv'
        ranked=folder/'enrichment/gsea_ranked_genes.tsv'
        if ranked.exists() and mp.exists() and de.exists() and c.get('core_id','ENTREZID')=='ENTREZID' and 'SYMBOL' in pd.read_table(mp,nrows=0).columns:
            mapped=read(mp)
            if 'SYMBOL' not in mapped:raise ValueError('Need SYMBOL mapping for gene panel')
            mapped=mapped.drop_duplicates('SYMBOL').drop_duplicates('ENTREZID',keep=False)
            lookup=dict(zip(mapped.ENTREZID,mapped.SYMBOL))
            fc=pd.to_numeric(read(de).set_index('gene').log2FoldChange,errors='coerce').to_dict()
            stat=pd.to_numeric(read(ranked).set_index('mapped_id').signed_stat,errors='coerce').to_dict()
            scores={lookup[i]:v for i,v in stat.items() if i in lookup and np.isfinite(v)}
            progs=defaultdict(list)
            for p in c.get('programs',[]):
                for g,r in read(p).groupby('program'):
                    for gene in r.gene.unique():progs[gene].append(g.replace('cnmf','C').replace('_','.'))
            top=c.get('core_terms',sorted([k for k in sel if q.at[k,comp]<=cutoff],key=lambda k:q.at[k,comp])[:5])
            assert len(top)<=5
            rows=[];hits={};genes=[]
            for k in top:
                if k not in q.index or not q.at[k,comp]<=cutoff:raise ValueError('Check core term significance '+k)
                ids=core[k].get(comp,set())
                hits[k]={lookup[i] for i in ids if i in lookup and lookup[i] in scores}
                for i in sorted(ids):
                    g=lookup.get(i,'')
                    rows.append([k,comp,i,g,stat.get(i),fc.get(g),','.join(sorted(progs[g]))])
            save(pd.DataFrame(rows,columns=['key','comparison','Entrez','gene','signed_stat','log2FC','programs']),'leading_edge_genes.tsv')
            freq=Counter(g for gs in hits.values() for g in gs)
            for k in top:
                genes+=sorted(hits[k]-set(genes),key=lambda g:(-freq[g],-abs(scores[g]),g))[:4]
            if genes:
                fig=page('Leading-edge genes and program membership' if c.get('programs') else 'Leading-edge genes',c.get('core_note',labels[order.index(comp)]),'03',(12,9))
                ax=fig.add_axes([.145,.146,.61,.603])
                mat=np.array([[scores[g] if g in hits[k] else np.nan for k in top] for g in genes])
                cols=[c.get('core_labels',{}).get(k,textwrap.fill(display(k),width=17,max_lines=3,placeholder='…')) for k in top]
                heat(ax,mat,np.ones_like(mat),cols,6)
                ax.set_yticks(range(len(genes)),genes,fontsize=10,fontstyle='italic')
                if c.get('programs'):fig.text(.784,.768,'cNMF programs',color=teal,weight='bold')
                for j,g in enumerate(genes if c.get('programs') else []):
                    fig.text(.784,.749-(j+.5)*.603/len(genes),', '.join(sorted(progs[g])) or '—',va='center',fontsize=9)
                fig.text(.045,.078,'Cells show the signed ranking statistic. Dashes indicate absence from the indicated set.',fontsize=9)
                fig.text(.045,.042,'Shared leading-edge genes are prioritized, followed by absolute ranking statistic.',fontsize=9,color=gray)
                scale(fig,[.755,.066,.195,.014],6,c.get('stat_label','Ranking statistic'))
                finish(fig,'03_core_genes.pdf')
            else:notes.append('核心比较无可展示的映射基因。')
        else:notes.append('缺少可核对的 Entrez 映射或差异表，省略基因图。')
    else:notes.append('指定核心比较没有结果。')
    if graph_path:
        import shutil
        for h in (Path(graph_path),Path(str(graph_path)+'.meta')):
            if h.is_file():shutil.copyfile(h,dest/'provenance'/h.name)
    if not graph_path and 'GO_BP' in reps:notes.append('没有 GO 图谱，仅按核心基因重叠去重。')
    report=['# '+c.get('title',pop),'',*c.get('summary',[]),'']
    titles={'01':'功能概览','02':'逐动物表达','03':'核心贡献基因'}
    report.append(' · '.join('['+titles[v.name[:2]]+'](figures/'+v.name+')' for v in sorted((dest/'figures').glob('*.pdf'))))
    report+=['',f'共 {len(terms)} 个至少一次达到阈值的条目，归为 {len(pool)} 组，展示 {len(sel)} 条探索结果和 {len(focus)} 条问题导向结果。',
             f'GO BP 唯一映射 {sum(bool(v) for v in go.values())}/{sum(db(k)=="GO_BP" for k in terms)}。其余仅按基因重叠处理。',
             '分库、同向且共同显著的比较参与去重。按最小 FDR 贪心选择代表，与代表的 Wang 相似度或各比较核心基因 Jaccard 中位数达到阈值即合并。主题来自关键词，选择只影响展示。未联合校正各比较。',
             '参数与来源见 [配置](provenance/config.json)。[全部分组](tables/functional_modules.tsv) · [展示数据](tables/representative_pathways.tsv) · [完整结果](supplement/)',*notes]
    (dest/'RESULTS.md').write_text('\n\n'.join(line for line in report if line)+'\n')
    (dest/'provenance/config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2))
    with (dest/'provenance/inputs.sha256').open('w') as h:
        for p in sorted(set(files+[Path(__file__)])):print(sha(p),p,sep='  ',file=h)
    import runpy
    base = Path(__file__).resolve().parents[1]
    helper = base / "modules/12-scrna-run-pathway-enrichment/scripts/visual_delivery.py"
    if not helper.is_file(): helper=base.parents[1]/"toolkit/python/visual_delivery.py"
    if helper.is_file():
        runpy.run_path(str(helper))["supplemental"](dest,"12")
if __name__=='__main__':main()
