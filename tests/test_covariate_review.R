source("modules/06-scrna-preprocess-and-cluster/scripts/assess_covariates.R")
meta <- data.frame(animal=c(rep("a",5),"b"), pop="one", row.names=letters[1:6])
pc <- cbind(1:6,6:1)
rownames(pc) <- rownames(meta)
metrics <- data.frame(depth=1:6, flat=1, incomplete=c(NA,2:6),row.names=rownames(meta))
check <- function(mat) assess_covariates(list(base=mat),meta,"animal","pop",metrics,4L)
a <- check(pc)
stopifnot(identical(a,check(pc[6:1,])),a$variance_fraction[1] > .999,
          all(c("small","constant","missing","ok") %in% a$status),
          inherits(try(check(pc[-1,]),silent=TRUE),"try-error"))
