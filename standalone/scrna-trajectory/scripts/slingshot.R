# Unoriented Slingshot sensitivity analysis from a completed run.py output.
args <- commandArgs(TRUE)
if(length(args)<3)stop("Usage: slingshot.R NEW_OUTPUT SAMPLE_COLUMN RUN_FOLDER [...]")
out=args[1]; sample_col=args[2]
suppressPackageStartupMessages(library(slingshot))
if(file.exists(out))stop("Use a fresh output folder")
dirs=args[-(1:2)]
run_name=function(d) if(basename(d)=="_data") basename(dirname(normalizePath(d))) else basename(d)
if(anyDuplicated(vapply(dirs,run_name,character(1))))stop("Use distinct folder names")
readtab=function(p)read.delim(p,check.names=FALSE,colClasses="character",na.strings=NULL)
save_table=function(x,name)write.table(x,file.path(dest,paste0(name,".tsv")),quote=FALSE,sep="\t",row.names=FALSE)
dir.create(out,recursive=TRUE)
writeLines(c(capture.output(sessionInfo()),args),file.path(out,'session.txt'))
for(d in dirs){
 cells=readtab(file.path(d,"cells.tsv"))
 ms=readtab(file.path(d,"multiscale.tsv"))
 stopifnot(all(c("component","cell_id",sample_col)%in%names(cells)),!anyDuplicated(cells$cell_id),
           identical(ms$cell_id,cells$cell_id),length(unique(cells$component))==1,
           all(nzchar(cells[[sample_col]])),nrow(ms)>=160,ncol(ms)>=6)
 x=as.matrix(ms[,paste0("MS",1:5)])
 storage.mode(x)="double";rownames(x)=ms$cell_id
 stopifnot(all(is.finite(x)))
 for(k in c(6,4,8)){
  dest=file.path(out,run_name(d),paste0("k",k))
  dir.create(dest,recursive=TRUE)
  set.seed(42)
  km=kmeans(x,k,nstart=25,iter.max=100)
  stopifnot(min(km$size)>ncol(x)+1)
  cl=paste0("N",km$cluster)
  fit=getLineages(x,clusterLabels=cl)
  tree=slingMST(fit)
  edges=igraph::as_data_frame(tree,what="edges")[,1:2]
  save_table(edges,"edges")
  save_table(data.frame(cell_id=cells$cell_id,node=cl,sample=cells[[sample_col]]),"nodes")
  save_table(as.data.frame(table(node=cl,sample=cells[[sample_col]])),"support")
  lin=slingLineages(fit)
  writeLines(vapply(lin,paste,collapse=" ",FUN.VALUE=""),file.path(dest,"paths.txt"))
  message(d," k=",k," paths=",length(lin))
  if(k!=6)next
  fit=getCurves(fit,approx_points=100)
  times=slingPseudotime(fit);weights=slingCurveWeights(fit)
  stopifnot(identical(rownames(times),ms$cell_id),all(is.finite(weights)),all(rowSums(weights)>0))
  save_table(data.frame(cell_id=ms$cell_id,times),"arc")
  save_table(data.frame(cell_id=ms$cell_id,weights),"weights")
  curves=slingCurves(fit)
  save_table(do.call(rbind,lapply(seq_along(curves),function(i){
   cr=curves[[i]]
   data.frame(path=i,cr$s[cr$ord,,drop=FALSE])
  })),"curves")
 }
}
writeLines("Algorithmic orientation only. No biological root or chronological direction.",file.path(out,"COMPLETE.txt"))

# Draw only after the native inference and its completion record have been saved.
if (basename(out)=="_data") {
 render=function(d) {
  where=file.path(out,run_name(d),"k6")
  points=readtab(file.path(where,"nodes.tsv"))
  coords=readtab(file.path(d,"multiscale.tsv"))
  paths=readtab(file.path(where,"curves.tsv"))
  xy=as.matrix(coords[,c("MS1","MS2")]); storage.mode(xy)="double"
  colors=c("#21668C","#BE4D29","#008572","#9467BD","#B8860B","#546477")
  plot(xy,pch=16,cex=.55,col=adjustcolor(colors[match(points$node,paste0("N",1:6))],alpha.f=.64),
       bty="l",xlab="Multiscale component 1",ylab="Multiscale component 2",
       main=paste(run_name(d)," /  Slingshot, k = 6"),sub="Undirected projection. Curves do not establish temporal order.")
  for(v in split(paths,paths$path)) lines(as.numeric(v[[2]]),as.numeric(v[[3]]),col="#24364B",lwd=1.4)
  legend("topright",legend=paste0("N",1:6),col=colors,pch=16,bty="n",ncol=2,cex=.8)
 }
 draw=function(){
  pdf(file.path(out,"slingshot.pdf"),width=8,height=6,useDingbats=FALSE)
  on.exit(dev.off())
  for(d in dirs)render(d)
 }
 draw()
 writeLines(c("# Slingshot","", "Undirected sensitivity review. Inspect support and paths for k = 4, 6 and 8.", "", "[Projected curves](slingshot.pdf)"),file.path(out,"RESULTS.md"))
 script=sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)[1])
 helper=file.path(dirname(normalizePath(script)),"visual_delivery.py")
 code=system2("python3",c(shQuote(helper),shQuote(out),"--standalone","trajectory"))
 if(code!=0) warning("Visual report unavailable. Original data and plot retained.")
}
