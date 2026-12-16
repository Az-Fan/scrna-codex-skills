# Read-only analysis views from registered outputs. No inference or refitting.
args <- commandArgs(TRUE)
root <- args[1]
paths <- readLines(args[2],warn=FALSE)
read <- function(p) read.delim(file.path(root,p),quote="",comment.char="",check.names=FALSE,stringsAsFactors=FALSE)
pal <- colorRampPalette(c("#2474a5","#fafafa","#cf512b"))(101)
fmt <- function(x) ifelse(is.finite(x),sprintf("%.2g",x),"-")
page <- function(m,title,sub,labels,lim=2,txt=NULL,q=NULL,notes=NULL,wide=FALSE){
  if(!nrow(m)||!ncol(m)) return()
  for(j in split(seq_len(ncol(m)),ceiling(seq_len(ncol(m))/12)))
  for(i in split(seq_len(nrow(m)),ceiling(seq_len(nrow(m))/46))){
    n=length(i); k=length(j)
    w=if(wide) 7.1 else 2.35
    pdfwidth=w+k*.72+if(is.null(notes)) .6 else 2.1
    f=tempfile(fileext=".pdf",tmpdir=args[3])
    pdf(f,width=pdfwidth,height=2.1+n*.21,useDingbats=FALSE)
    par(mar=rep(0,4),xaxs="i",yaxs="i")
    plot.new();plot.window(c(0,pdfwidth),c(0,2.1+n*.21))
    y=.52+(n-seq_len(n))*.21
    x=w+(seq_len(k)-.5)*.72
    label=function(x,y,z,size=.78,...) {
      z=iconv(z,to="ASCII//TRANSLIT",sub="?")
      text(x,y,z,cex=size,...)
    }
    h=max(y)
    label(.18,h+1.34,title,min(1.05,(pdfwidth-.4)/max(strwidth(title),.1)),adj=0,font=2,col="#103e58")
    label(.18,h+1.04,sub,min(.77,(pdfwidth-.4)/max(strwidth(sub),.1)),adj=0,col="#425566")
    label(.18,.18,sprintf("Rows %d-%d of %d   |   columns %d-%d   |   grey = unavailable",min(i),max(i),nrow(m),min(j),max(j)),.68,adj=0)
    rect(.14,y-.101,pdfwidth-.15,y+.101,col=rep(c("#f0f4f6","white"),length.out=n),border=NA)
    for(a in seq_along(i)){
      s=labels[i[a]]
      label(.2,y[a],s,min(.78,(w-.27)/max(.1,strwidth(s))),adj=0)
    }
    for(b in seq_along(j)){
      v=m[i,j[b]]; s=colnames(m)[j[b]]
      label(x[b],h+.17,s,min(.74,.76/max(.1,strwidth(s))),srt=52,adj=0)
      color=pal[round(pmax(-1,pmin(1,v/lim))*50)+51]
      rect(x[b]-.353,y-.101,x[b]+.353,y+.101,col=ifelse(is.finite(v),color,"#dfe3e5"),border=NA)
      if(!is.null(txt)){
        sig=if(is.null(q)) rep(FALSE,n) else is.finite(q[i,j[b]]) & q[i,j[b]]<=.05
        label(x[b],y,ifelse(is.finite(v),paste0(txt[i,j[b]],ifelse(sig," *","")),""),.73,font=ifelse(sig,2,1),col=ifelse(is.finite(v)&abs(v)>.74*lim,"white","#162b37"))
      }
    }
    if(!is.null(notes)){
      xx=w+k*.72+.16
      label(xx,h+.24,names(notes),.76,adj=0,font=2)
      label(xx,y,notes[[1]][i],.76,adj=0,family="mono")
    }
    dev.off()
    cat(basename(f),"\n",sep="",file=args[4],append=TRUE)
  }
}
for(p in grep("review_sample_cluster_counts.tsv$",paths,value=TRUE)){
  z=read(p)
  m=as.matrix(xtabs(cells~cluster+sample,z))
  v=m/rowSums(m)
  page(v,paste(basename(p)," / sample contribution"),"Cell counts   |   red = greater share within cluster (0 to 100%)",paste("Cluster",rownames(m)),1,m)
}
sample_pages=FALSE
for(p in grep("/all_genes.tsv$",paths,value=TRUE)){
  obj=file.path(dirname(p),"pseudobulk_data.rds")
  if(!obj %in% paths) next
  z=read(p); x=readRDS(file.path(root,obj)); a=x$normalized_counts
  if(is.null(a)||!all(c("padj","gene","log2FoldChange") %in% names(z))) next
  z=z[is.finite(z$padj)&z$gene %in% rownames(a),]
  if(!nrow(z)) next
  z=z[order(z$padj,-abs(z$log2FoldChange)),]
  n=max(30,sum(z$padj<=.05)); z=head(z,n)
  m=log2(1+a[z$gene,,drop=FALSE])
  cond=x$coldata[colnames(m),"condition"]
  if(length(cond)==ncol(m))colnames(m)=paste(cond,colnames(m))
  v=t(scale(t(m)))
  sample_pages=TRUE
  page(v,gsub("comparisons/","",dirname(p)),"Top 30 by adj.P + all adj.P <= .05   |   row Z of log2(norm + 1), blue -2 to red +2   |   numbers = log2(norm + 1)",z$gene,2,round(m,1),notes=list("log2FC    adj.P"=sprintf("%+6.2f  %7.2g",z$log2FoldChange,z$padj)))
}
collect=function(pattern,mode){
  items=list()
  for(p in grep(pattern,paths,value=TRUE)){
    z=read(p)
    if(!nrow(z)) next
    if(mode=="DE"){
      if(!all(c("gene","padj","log2FoldChange") %in% names(z)))next
      key=z$gene; value=z$log2FoldChange; q=z$padj; lab=key
    }else{
      z=z[z$method==mode,,drop=FALSE]
      if(!nrow(z))next
      key=paste(z$database,z$ID)
      desc=z$Description
      if(length(args)>4){
        lookup=read.delim(args[5],quote="",comment.char="")
        ix=match(paste(z$database,z$ID),paste(lookup$database,lookup$ID))
        desc[!is.na(ix)]=lookup$Description[ix[!is.na(ix)]]
      }
      lab=paste(z$database,gsub("_"," ",sub("^(HALLMARK|REACTOME|GOBP|GOCC|GOMF)_","",desc)))
      value=if(mode=="GSEA")z$NES else z$FoldEnrichment
      q=z$p.adjust
    }
    run=if(dirname(p)==".")"" else dirname(p)
    id=trimws(paste(run,z$population,z$comparison_id))
    if(mode=="GSEA"&&nzchar(run)&&length(unique(id))==1&&mode!="ORA")id=rep(if(run==unique(z$comparison_id)[1])run else paste(run,unique(z$comparison_id)[1]),nrow(z))
    if(mode=="ORA")id=paste(id,z$direction)
    items[[p]]=data.frame(key,lab,id,value,q)
  }
  if(!length(items))return()
  d=do.call(rbind,items)
  if(anyDuplicated(d[c("key","id")]))stop("Ambiguous matrix keys")
  if(mode=="DE" && sample_pages && length(unique(d$id))==1)return()
  a=d[is.finite(d$q),]
  a=a[order(a$q,-abs(a$value)),]
  a=a[!duplicated(a$key),]
  a=head(a,max(30,sum(a$q<=.05)))
  if(!nrow(a))return()
  m=q=matrix(NA_real_,nrow(a),length(unique(d$id)),dimnames=list(a$key,unique(d$id)))
  idx=cbind(match(d$key,a$key),match(d$id,colnames(m)))
  ok=!is.na(idx[,1])
  m[idx[ok,,drop=FALSE]]=d$value[ok]
  q[idx[ok,,drop=FALSE]]=d$q[ok]
  title=switch(mode,DE="Differential expression   /   log2 fold change",GSEA="GSEA   /   normalized enrichment score",ORA="ORA   /   fold enrichment by direction")
  limit=if(mode=="ORA")5 else 2
  notes=if(ncol(m)==1) list("adj.P"=fmt(q[,1])) else NULL
  page(m,title,paste0("Top 30 + all with any adj.P <= .05   |   * adj.P <= .05   |   colour clipped at ",limit,"   |   ranked by minimum adj.P"),a$lab,limit,round(m,2),q,notes=notes,wide=mode!="DE")
}
collect("(^|/)all_comparisons.tsv$","DE")
for(mode in c("GSEA","ORA"))collect("(^|/)enrichment_all_comparisons.tsv$",mode)
for(p in grep("representative_pathways.tsv$",paths,value=TRUE)){
  z=read(p)
  if(!nrow(z)||anyDuplicated(z[c("key","comparison")]))next
  keys=unique(z$key)
  m=q=matrix(NA_real_,length(keys),length(unique(z$comparison)),dimnames=list(keys,unique(z$comparison)))
  idx=cbind(match(z$key,keys),match(z$comparison,colnames(m)))
  m[idx]=z$NES;q[idx]=z$FDR
  labels=z$label[match(keys,z$key)]
  page(m,"Selected module representatives   /   NES","* FDR <= .05   |   blue -2 to red +2   |   existing compact selection",labels,2,round(m,2),q,wide=TRUE)
  g=file.path(dirname(p),"leading_edge_genes.tsv")
  if(!g %in% paths)next
  genes=read(g)
  for(group in unique(genes$comparison)){
    a=genes[genes$comparison==group & genes$key %in% keys,,drop=FALSE]
    if(!nrow(a))next
    kk=intersect(keys,a$key)
    ids=names(sort(table(as.character(a$Entrez)),decreasing=TRUE))
    v=matrix(NA_real_,length(ids),length(kk),dimnames=list(ids,labels[match(kk,keys)]))
    ii=cbind(match(as.character(a$Entrez),ids),match(a$key,kk))
    v[ii]=a$log2FC
    labs=a$gene[match(ids,as.character(a$Entrez))]
    page(v,paste("Leading edge   /",group),"log2FC in selected sets   |   grey = absent or unavailable   |   blue -1 to red +1",labs,1,ifelse(abs(v)<0.005 & v!=0,ifelse(v>0,"+<.005","-<.005"),round(v,2)))
  }
}
