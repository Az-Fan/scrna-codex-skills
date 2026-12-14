suppressPackageStartupMessages(library(GO.db))
a <- commandArgs(TRUE)[1]
parents <- as.list(GOBPPARENTS)
ids <- names(parents)
terms <- Term(GOTERM[ids])
tab <- data.frame(id=rep(ids,lengths(parents)),term=rep(unname(terms[ids]),lengths(parents)),
                  relation=unlist(lapply(parents,names)),parent=unname(unlist(parents)))
write.table(tab,a,sep="\t",quote=FALSE,row.names=FALSE)
writeLines(c(paste("GO.db",packageVersion("GO.db")),capture.output(print(metadata(GO.db)))),paste0(a,".meta"))
