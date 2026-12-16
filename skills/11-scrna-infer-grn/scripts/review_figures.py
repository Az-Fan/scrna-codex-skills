"""Render a compact set of English review panels from complete tables."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from review import digest,require

palette = LinearSegmentedColormap.from_list('activity',['#21567d','#80b6cd','#f7f7f5','#e99973','#ad392b'])
ink = '#19344c'
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False})


def heat(x,title,sub,label,limit,filename,mark=None,angle=0):
    fig,ax = plt.subplots(figsize=(max(7,.46*x.shape[1]+3),max(4,.24*len(x)+2.2)))
    im = ax.imshow(x,aspect='auto',cmap=palette,vmin=-limit,vmax=limit)
    ax.set_facecolor('#d4d8da')
    ax.set_xticks(range(len(x.columns)),x.columns,rotation=angle,ha='right' if angle else 'center')
    ax.set_yticks(range(len(x)),x.index)
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    if mark is not None:
        i,j = np.where(mark)
        ax.scatter(j,i,s=7,color=ink)
    ax.set_title(title+'\n',loc='left',weight='bold',fontsize=14,color=ink)
    ax.text(0,1.02,sub,transform=ax.transAxes,fontsize=8)
    fig.colorbar(im,ax=ax,fraction=.04,pad=.03,shrink=.8,label=label)
    fig.savefig(filename,bbox_inches='tight',pad_inches=.25)
    plt.close(fig)


def draw(root,style=None):
    manifest=json.loads((root/'manifest.json').read_text())
    cfg=manifest['config']
    require((root/'RESULTS.md').is_file(),'Review incomplete')
    options=json.loads(style.read_text()) if style else {}
    out=root/'figures'
    out.mkdir()
    if style:
        (out/'selection.json').write_text(json.dumps(options,indent=2))
    def read(key):
        return pd.read_table(root/'tables'/(key+'.tsv'))
    m=read('sample_activity')
    tasks=cfg['tasks']
    if 'specificity' in tasks:
        rss=read('rss')
        cl=sorted(rss.cluster.astype(str).unique(),key=lambda x:(not x.isdigit(),int(x) if x.isdigit() else x))
        sub=m[m.scope.isin(['cluster_'+k for k in cl])].copy()
        sub.scope=sub.scope.str[8:]
        n=sub.groupby('scope').low.apply(lambda x:(~x).sum())
        # Prefer supported strata. Show sparse clusters with explicit coverage.
        cols=rss.regulon.unique()
        mat=sub[cols].where(~sub.low,axis=0).groupby(sub.scope).mean().T[cl]
        ranks=rss.pivot(index='regulon',columns='cluster',values='mean')
        ranks.columns=ranks.columns.astype(str)
        z=mat.sub(mat.mean(axis=1),axis=0).div(mat.std(axis=1).replace(0,np.nan),axis=0)
        chosen=[]
        for k in cl:
            if n[k]<2:
                continue
            # With two clusters sample SD gives |z| = 1/sqrt(2) for every varying row.
            eligible = z[k] > 0 if len(cl)==2 else z[k] >= 1
            top=ranks[k][eligible].nlargest(2)
            chosen.extend(top.index)
        if chosen:
            x=z.loc[list(dict.fromkeys(chosen))].copy()
            x.columns=[f'{k}\n({n[k]})' for k in cl]
            heat(x,'Regulon activity across cell clusters',
                 'Cluster ID (eligible samples)   /   Equal sample weights   /   Grey indicates unavailable activity',
                 'Row z-score',2.5,out/'01_clusters.pdf')
    if 'effects' in tasks:
        focus=cfg.get('focus','all')
        x=m[m.scope==focus].copy()
        order=cfg.get('group_order',list(x.condition.unique()))
        require(set(order)==set(x.condition),'Invalid group order')
        d=read('contrasts')
        d=d[(d.scope==focus)&d.stable]
        picks=[]
        for _,part in d.groupby('contrast',sort=False):
            picks.extend(part.loc[part.delta.abs().nlargest(3).index,'regulon'])
        picks=list(dict.fromkeys(picks))[:12]
        if not picks:
            picks=read('contrasts').regulon.unique()[:6].tolist()
        picks=options.get('regulons',picks)
        more=options.get('sensitivity',[])
        sets=[focus]+more
        require(len(sets)<=3 and len(picks)>0 and set(sets)<=set(m.scope) and set(picks)<=set(m),'Unknown scope or regulon')
        rows=int(np.ceil(len(picks)/3))
        fig,axes=plt.subplots(rows,3,figsize=(10,rows*2.12+1),squeeze=False)
        fig.subplots_adjust(left=.08,right=.98,top=1-.91/(rows*2.12+1),bottom=.68/(rows*2.12+1),hspace=.64,wspace=.36)
        fig.text(.08,1-.3/(rows*2.12+1),'Regulon activity by biological sample',size=15,weight='bold')
        fig.text(.08,1-.56/(rows*2.12+1),'One point per sample and scope    /    Bars show means    /    '+'      '.join(sym+' '+label for sym,label in zip(['●','▲','■'],sets)))
        for i,ax in enumerate(axes.flat):
            if i>=len(picks):
                ax.axis('off')
                continue
            name=picks[i]
            ax.set_title(name,loc='left',weight='bold',color=ink)
            for j,k in enumerate(order):
                for h,scope in enumerate(sets):
                    v=m.loc[(m.scope==scope)&(m.condition==k),name].dropna().values
                    if not len(v):
                        continue
                    color=['#174b70','#d67535','#009080'][h]
                    pos=j+(h-(len(sets)-1)/2)*.26
                    pts=pos+(np.arange(len(v))-(len(v)-1)/2)*.12/max(len(v)-1,1)
                    ax.scatter(pts,v,color=color,s=16,zorder=4,marker=['o','^','s'][h])
                    ax.hlines(np.mean(v),pos-.112,pos+.112,color=color,lw=1.3)
                if j:
                    ax.axvline(j-.5,color='#e3e8e9',lw=.7,zorder=-1)
            ax.set_xticks(range(len(order)),[v.replace('_','\n') for v in order],fontsize=7)
            ax.tick_params(axis='y',labelsize=8)
            ax.set_ylabel('Mean AUC',size=8)
            ax.margins(x=.1,y=.18)
        fig.savefig(out/'02_samples.pdf',bbox_inches='tight',pad_inches=.25)
        plt.close(fig)
    if 'functional' in tasks:
        links=read('associations')
        scope=cfg.get('link_scope','pooled')
        f=links[links.scope==scope].copy()
        require(len(f)>0,'Unknown association scope')
        f['supported']=(f.n>=cfg.get('min_support',4))&(f.agree>=.75*f.n)&(f.original*f.rho>0)
        f['strength']=f.rho.abs().where(f.supported)
        if 'gsea' in cfg:
            g=pd.read_table(cfg['gsea'])
            require(not g.duplicated(['program','task_id']).any(),'Duplicate program per GSEA task')
            join=f.merge(g,on='program',how='inner')
            join.to_csv(out/'gsea_links.tsv',sep='\t',index=False)
            (out/'gsea.sha256').write_text(digest(cfg['gsea'])+'  '+cfg['gsea']+'\n')
        key=f.groupby('program').strength.max().dropna().nlargest(18).index
        key=options.get('programs',key)
        if len(key):
            keep=f[f.program.isin(key)].groupby('regulon').strength.max().dropna().nlargest(18).index
            keep=options.get('regulons',keep)
            mat=f.pivot(index='regulon',columns='program',values='rho').loc[keep,key]
            mask=f.pivot(index='regulon',columns='program',values='supported').loc[keep,key]
            heat(mat,'Regulon associations with cell programs',
                 scope.replace('_',' ')+'   /   Shared genes removed from target scores   /   Dots mark consistent direction across samples',
                 'Median within-sample correlation',max(.1,np.nanmax(abs(mat.values))),out/'03_programs.pdf',mask,48)
    (out/'render.sha256').write_text(digest(__file__)+'  '+__file__+'\n')
    if root.name=='_data':
        import runpy
        base=Path(__file__).resolve().parents[1]
        helper=base/'modules/17-scrna-infer-grn/scripts/visual_delivery.py'
        if not helper.is_file():helper=base.parents[1]/'toolkit/python/visual_delivery.py'
        runpy.run_path(str(helper))['supplemental'](root,'17')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('review_dir',type=Path)
    parser.add_argument('--selection',type=Path)
    args=parser.parse_args()
    draw(args.review_dir,args.selection)
