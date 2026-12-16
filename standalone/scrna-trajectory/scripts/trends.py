"""Replicate-aware summaries along an independently selected ordering."""
from pathlib import Path
import argparse, os, sys, json
from runtime import activate
activate()
import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from scipy.interpolate import UnivariateSpline
p=argparse.ArgumentParser(description=__doc__)
for key in ('cells','sample','axis','features','output'):p.add_argument('--'+key,required=True)
p.add_argument('--bins',type=int,default=10)
p.add_argument('--min-cells',type=int,default=5)
p.add_argument('--min-samples',type=int,default=2)
args=p.parse_args()
def load(path):return pd.read_table(path,dtype=str,keep_default_na=False).set_index('cell_id',verify_integrity=True)
cells=load(args.cells)
features=load(args.features).astype(float)
if set(features.index)!=set(cells.index) or not np.isfinite(features.to_numpy()).all():p.error('Check barcodes and numeric features')
t=cells[args.axis].astype(float)
if not np.isfinite(t).all() or t.nunique()<4 or args.bins<4 or args.min_cells<1 or args.min_samples<1:p.error('Check ordering and support thresholds')
g=cells[args.sample]
if g.eq('').any():p.error('Empty sample ID')
out=Path(args.output)
out.mkdir(parents=True)
bins=pd.cut(t,args.bins,labels=False,include_lowest=True)
summ=features.loc[cells.index].groupby([g,bins])
means=summ.mean()
sizes=summ.size().rename('cells')
means.join(sizes).to_csv(out/'within_sample.tsv',sep='\t')
filtered=means[sizes>=args.min_cells].groupby(level=1)
avg=filtered.mean().join(filtered.size().rename('support')).reindex(range(args.bins))
avg['support']=avg.support.fillna(0).astype(int)
avg['usable']=avg.support>=args.min_samples
avg.loc[~avg.usable,features.columns]=np.nan
avg.to_csv(out/'across_samples.tsv',sep='\t')
(out/'config.json').write_text(json.dumps(vars(args),indent=2))
if not avg.usable.any():sys.exit('Insufficient replicate support. See across_samples.tsv')
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams['pdf.fonttype']=42
with PdfPages(out/'trends.pdf') as pdf:
    for offset in range(0,len(features.columns),6):
        fig,axes=plt.subplots(2,3,figsize=(11,6),layout='constrained')
        for ax,n in zip(axes.flat,range(offset,offset+6)):
            if n>=len(features.columns):ax.axis('off');continue
            key=features.columns[n]
            u=means.loc[sizes>=args.min_cells,key]
            ax.scatter(u.index.get_level_values(1)+1,u,color='#a2b4c3',s=13)
            ax.plot(avg.index+1,avg[key],'.-',color='#00696e',lw=1)
            for _,block in avg.groupby((~avg.usable).cumsum()):
                v=block.loc[block.usable,key]
                if len(v)>=5:
                    fit=UnivariateSpline(v.index+1,v.to_numpy(),k=3,s=.15*len(v)*v.var())
                    z=np.linspace(v.index[0]+1,v.index[-1]+1,120)
                    ax.plot(z,fit(z),'--',color='#b25228',lw=1)
            ax.set(title=key,xlabel=args.axis+' bin')
            ax.spines[['top','right']].set_visible(False)
        fig.suptitle('Sample means (grey), equal-weight means (teal) and descriptive splines (dashed)')
        pdf.savefig(fig);plt.close(fig)

from visual_delivery import supplemental
supplemental(out,"trajectory")
