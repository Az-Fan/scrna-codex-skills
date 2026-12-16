# Export existing PCs and selected metadata only. No changes to the input object.
args <- commandArgs(TRUE)
if(length(args)<5) stop("Usage: Rscript export_seurat.R input.qs output_folder pca n_pcs sample_column [cluster_column ...]")
suppressPackageStartupMessages(library(Seurat))
obj <- if(grepl("\\.qs$",args[1])) qs::qread(args[1]) else readRDS(args[1])
pcs <- Embeddings(obj, reduction=args[3])[,seq_len(as.integer(args[4])),drop=FALSE]
cols <- args[5:length(args)]
stopifnot(!anyDuplicated(rownames(pcs)),all(is.finite(pcs)),all(cols %in% names(obj[[]])),all(rownames(pcs)%in%rownames(obj[[]])))
meta <- obj[[]][rownames(pcs),cols,drop=FALSE]
if(file.exists(args[2])) stop("Choose a fresh output folder")
dir.create(args[2], recursive=TRUE)
save_tab <- function(x,file) write.table(data.frame(cell_id=rownames(x),x,check.names=FALSE),file.path(args[2],file),sep="\t",quote=FALSE,row.names=FALSE)
save_tab(pcs,"pcs.tsv")
save_tab(meta,"metadata.tsv")
