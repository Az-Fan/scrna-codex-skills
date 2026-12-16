# Single unbranched path. Progressive fitting adapted from sc06 fit_pc.
args <- commandArgs(TRUE)
d <- read.delim(args[1], row.names=1, check.names=FALSE)
x <- as.matrix(d)
set.seed(as.integer(args[4]))
fit <- NULL
tab <- list()
for (i in 2:7) {
  fit <- if (i==2) princurve::principal_curve(x,df=i) else princurve::principal_curve(x,df=i,start=fit)
  t <- fit$lambda
  stopifnot(all(is.finite(t)),diff(range(t))>0)
  if(t[match(args[2],rownames(x))]>t[match(args[3],rownames(x))]) t <- -t
  tab[[paste0("df",i)]] <- (t-min(t))/diff(range(t))
}
write.table(data.frame(cell_id=rownames(x),tab),args[5],sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c(paste("princurve",packageVersion("princurve")),capture.output(sessionInfo())),paste0(args[5],".session"))
