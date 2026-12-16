"""Offline figure navigation. No analysis dependencies. Ghostscript is optional."""
import base64, hashlib, json, os, shutil, subprocess, tempfile, sys
from pathlib import Path
from urllib.parse import quote
from html import escape as esc
from collections import defaultdict

HTML='00_导航.html'
PDF='00_关键图.pdf'
LABEL={'mouse':'逐鼠表达','volcano':'火山图','MA_plot':'MA 图','top_DE_heatmap':'差异表达热图',
 'pseudobulk_PCA':'样本 PCA','DEG_count_summary':'差异基因数量','01_function_overview':'通路总览',
 '02_function_dynamics':'逐动物评分','03_core_genes':'核心贡献基因','cross_cohort':'跨队列对照',
 'enrichment_dotplot_overview':'富集总览','enrichment_ora_overview':'ORA 总览'}
def label(p):
    k=Path(p).stem
    return LABEL.get(k,k.replace('gsea_nes_','GSEA · ').replace('enrichment_dotplot_','ORA · ').replace('_',' ').upper())
def link(p,t):
    return '<a href="'+quote(str(p))+'">'+esc(t)+'</a>'
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def atomic(p,data):
    if p.is_symlink() or (p.exists() and (not p.is_file() or p.stat().st_nlink!=1)):
        raise ValueError('Shared or unsafe destination '+str(p))
    with tempfile.NamedTemporaryFile(dir=p.parent,delete=False) as f:
        f.write(data);os.fchmod(f.fileno(),0o644)
    os.replace(f.name,p)
def render(root, spec=None, compact=False):
    root=Path(root).resolve(strict=True)
    spec=spec or {}
    def valid(name):
        p=root/name
        return not Path(name).is_absolute() and '..' not in Path(name).parts and p.is_file() and p.resolve()==p and p.stat().st_size
    reg='_provenance/result_delivery.json'
    auto=not spec and valid(reg)
    info=json.loads((root/reg).read_text()) if auto else {}
    if auto and info.get('exit_status')!=0:return
    if spec:
        names=[str(p.relative_to(root)) for p in root.rglob('*') if p.suffix.lower() in ('.png','.pdf') and not p.name.startswith('00_') and '_provenance' not in p.parts]
    else:
        names=list(info.get('current_files',[]))
        if compact:
            folder='compact/figures' if (root/'compact/figures').is_dir() else 'figures'
            names.extend(str(p.relative_to(root)) for p in (root/folder).glob('*.pdf'))
    if auto and valid('task_status.tsv'):
        import csv
        with (root/'task_status.tsv').open() as f:
            failed={row.get('task_id') for row in csv.DictReader(f,delimiter='\t') if row.get('status') in ('skipped','failed')}
        names=[p for p in names if not (p.startswith('comparisons/') and p.split('/')[1] in failed)]
    files=sorted({p for p in names if p.endswith(('.pdf','.png')) and not Path(p).name.startswith('00_') and valid(p)})
    if not files:return
    title=spec.get('title',root.name)
    if auto and info.get('status')!='completed':title+=' · '+str(info.get('status'))
    main=spec.get('main',[])
    if not main:
        tasks={p.split('/')[1] for p in files if p.startswith('comparisons/')}
        order=['01_function_overview','02_function_dynamics','03_core_genes'] if compact else []
        if len(tasks)<=1:order+=['volcano','top_DE_heatmap','pseudobulk_PCA','enrichment_dotplot_overview','enrichment_ora_overview']
        order+=['DEG_count_summary']
        main=[(p,label(p),str(Path(p).parent)) for name in order for p in files if Path(p).stem==name][:4]
    tables=spec.get('tables',[]) or [(p,p) for p in ['task_status.tsv','all_comparisons.tsv','significant_all_comparisons.tsv','enrichment_all_comparisons.tsv','compact/RESULTS.md','tables/representative_pathways.tsv'] if valid(p) and (not auto or p in names or compact and p.startswith('compact/'))]
    if valid('RESULTS.md'):tables=[('RESULTS.md','分析报告')]+tables
    for p,_,_ in main:
        if p not in files:raise ValueError('Missing primary figure '+p)
    for p,_ in tables:
        if not valid(p):raise ValueError('Missing table '+p)
    record=root/'.figure-index.json'
    old=json.loads(record.read_text()) if record.exists() else {}
    for n in (HTML,PDF):
        if (root/n).exists() and old.get(n)!=digest(root/n):raise ValueError('Unmanaged output '+n)
    gs=shutil.which('gs')
    def convert(device,paths,out,opts):
        cmd=[gs,'-q','-dSAFER','-dBATCH','-dNOPAUSE','-sDEVICE='+device,'-sOutputFile='+str(out),*opts,'-f',*[str(root/p) for p in paths]]
        subprocess.run(cmd,check=True,timeout=100,stdout=subprocess.DEVNULL)
    parts=[];outputs={}
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        tmp=Path(tmp)
        if gs and main and all(p.endswith('.pdf') for p,_,_ in main):
            convert('pdfwrite',[p for p,_,_ in main],tmp/'key.pdf',['-dAutoRotatePages=/None'])
            outputs[PDF]=(tmp/'key.pdf').read_bytes()
        for i,(p,t,hint) in enumerate(main,1):
            preview=''
            if gs and p.endswith('.pdf'):
                convert('jpeg',[p],tmp/'preview.jpg',['-dFirstPage=1','-dLastPage=1','-dJPEGQ=90','-dTextAlphaBits=4','-dGraphicsAlphaBits=4','-dFIXEDMEDIA','-dPDFFitPage','-g960x680'])
                preview='<img alt="" src="data:image/jpeg;base64,'+base64.b64encode((tmp/'preview.jpg').read_bytes()).decode()+'">'
            elif p.endswith('.png'):preview='<img alt="" src="'+quote(p)+'">'
            parts.append(f'<a class="card" href="{quote(p)}"><strong>{i:02}　{esc(t)}</strong><small>{esc(hint)}</small>{preview}</a>')
    groups=defaultdict(list)
    for p in files:
        if p in [v[0] for v in main]:continue
        folder=str(Path(p).parent)
        groups[spec.get('groups',{}).get(folder,folder)].append(link(p,label(p)))
    listing=''.join('<section><b>'+esc(k)+'</b><div>'+''.join(v)+'</div></section>' for k,v in sorted(groups.items()))
    nav=(link(PDF,'连续阅读关键图') if PDF in outputs else '')+''.join(link(p,t) for p,t in tables)
    page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>'''+esc(title)+'''</title><style>
*{box-sizing:border-box}body{margin:4vh auto;padding:0 4%;max-width:1240px;background:#f3f6f7;color:#152e41;font:16px/1.6 system-ui,sans-serif}
h1{font-size:clamp(22px,3vw,32px);margin:6px 0}h2{font-size:20px;margin:28px 0 12px}
a{color:#006a68;text-decoration:none}a:hover{text-decoration:underline}a:focus{outline:3px solid #dd8545}
nav,section div{display:flex;flex-wrap:wrap;gap:6px 16px}nav{align-items:center;margin:18px 0}nav a:first-child{background:#006a68;color:white;border-radius:7px;padding:8px 16px}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(400px,100%),1fr));gap:18px}
.card,section{background:white;border:1px solid #d8e2e6;padding:16px;border-radius:10px;overflow-wrap:anywhere}
.card:hover{border-color:#007978}strong{font-size:19px}small{display:block;color:#4c6473;font-size:14px}
img{display:block;width:100%;max-height:365px;object-fit:contain}section{margin:8px 0}section b{font-size:15px}section div{margin-top:6px}
</style><body><small>'''+esc(spec.get('subtitle','分析结果'))+'</small><h1>'+esc(title)+'</h1>'+esc(spec.get('summary',''))+'<nav>'+nav+'</nav>'
    if parts:page+='<h2>关键图　<small style="display:inline">点击查看原图</small></h2><main>'+''.join(parts)+'</main>'
    if listing:page+='<h2>'+('补充图' if parts else '按比较查看')+' · '+str(sum(map(len,groups.values())))+'</h2>'+listing
    outputs[HTML]=(page+'</body></html>').encode()
    if PDF not in outputs and (root/PDF).exists():raise ValueError('Cannot refresh existing PDF. Check Ghostscript and figure selection.')
    for n,data in outputs.items():atomic(root/n,data)
    atomic(record,json.dumps({**{n:digest(root/n) for n in outputs},'main':main,'sources':files},ensure_ascii=False,indent=2).encode())
    md=root/'RESULTS.md'
    if valid('RESULTS.md') and md.stat().st_nlink==1:
        lines=md.read_text().splitlines()
        lines=[line for line in lines if '<!-- figure-index -->' not in line]
        lines.insert(1,' · '.join('['+t+']('+n+')' for n,t in [(PDF,'关键图合订本'),(HTML,'全部图表导航')] if n in outputs)+' <!-- figure-index -->')
        atomic(md,('\n'.join(lines)+'\n').encode())
    print('Figure index:',root/HTML)
    return list(outputs)

def deliver(root,**kw):
    try:return render(root,**kw)
    except Exception as exc:print('Figure navigation warning:',exc,file=sys.stderr)

if __name__=='__main__':
    import argparse
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('root');a.add_argument('--spec');a.add_argument('--compact',action='store_true')
    args=a.parse_args()
    render(args.root,json.loads(Path(args.spec).read_text()) if args.spec else None,args.compact)
