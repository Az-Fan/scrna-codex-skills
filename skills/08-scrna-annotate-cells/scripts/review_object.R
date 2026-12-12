# Usage: Rscript review_object.R <prepare-config.json> <verify|restore|clean>
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, args[2] %in% c("verify","restore","clean"))
library(Seurat)
read_json <- function(path) jsonlite::read_json(path,simplifyVector=FALSE)
hash <- function(path) digest::digest(file=path,algo="sha256")
config <- read_json(args[1])
review <- normalizePath(config$output_dir,mustWork=TRUE)
root <- dirname(review)
record_path <- file.path(review,"_provenance","annotation_review_record.json")
record <- read_json(record_path)
source_path <- config$input$object
target <- file.path(review,"clustered_object.qs")
stopifnot(identical(config$workflow$action,"prepare_review"),
          identical(hash(source_path),record$source_object$sha256),
          identical(config$metadata$cluster,record$cluster_column))
read_obj <- function(path) if (grepl("[.]qs$",path)) qs::qread(path) else readRDS(path)
main <- function() {
  obj <- read_obj(source_path)
  if (!is.null(config$markers$assay)) DefaultAssay(obj) <- config$markers$assay
  clusters <- as.character(obj[[]][[record$cluster_column]])
  stopifnot(length(clusters)==ncol(obj), !anyNA(clusters))
  nums <- suppressWarnings(as.numeric(unique(clusters)))
  ids <- if (anyNA(nums)) sort(unique(clusters)) else unique(clusters)[order(nums)]
  Idents(obj) <- factor(clusters,levels=ids)
  temp <- tempfile(tmpdir=review,fileext=".qs")
  on.exit(unlink(temp))
  qs::qsave(obj,temp)
  actual <- hash(temp)
  message("Rebuilt SHA256 ",actual)
  if (!identical(actual,record$apply_object$sha256)) stop("Reconstruction differs. Keep the prepared object.")
  if (args[2]=="restore") {
    if (!file.exists(target)) stopifnot(file.link(temp,target))
    stopifnot(identical(hash(target),actual))
    return(invisible(NULL))
  }
  stopifnot(identical(hash(target),actual))
  if (args[2]=="verify") return(invisible(NULL))
  delivery <- read_json(file.path(root,"_provenance","result_delivery.json"))
  stopifnot(basename(review)=="review", !nzchar(Sys.readlink(target)),
            identical(delivery$status,"completed"), identical(delivery$action,"apply_confirmed"),
            !identical(normalizePath(source_path),normalizePath(target)))
  approval <- read_json(file.path(root,"_provenance","annotation_approval_record.json"))
  stopifnot(identical(approval$review_run_id,record$review_run_id),
            identical(approval$apply_object_sha256,actual),
            identical(approval$review_record_sha256,hash(record_path)),
            identical(approval$decision_sha256,hash(file.path(review,"decisions.tsv"))))
  final <- read_obj(file.path(root,"annotated_object.qs"))
  cells <- read.delim(file.path(root,"cell_annotations.tsv"),colClasses="character",check.names=FALSE)
  stopifnot(validObject(final), identical(colnames(obj),colnames(final)),
            identical(colnames(final),cells$cell_id),identical(clusters,cells$cluster))
  for (key in setdiff(names(cells),c("cell_id","sample","condition","cluster"))) {
    stopifnot(key %in% names(final[[]]), identical(as.character(final[[]][[key]]),cells[[key]]))
  }
  stopifnot(identical(SeuratObject::GetAssayData(obj,layer="counts"),
                      SeuratObject::GetAssayData(final,layer="counts")))
  log <- list(path=target, sha256=actual, bytes=file.size(target),
              source_sha256=record$source_object$sha256, prepare_config=normalizePath(args[1]),
              review_run_id=record$review_run_id, verified_at=as.character(Sys.time()))
  jsonlite::write_json(log,file.path(root,"_provenance","review_object_verification.json"),
                       auto_unbox=TRUE,pretty=TRUE)
  stopifnot(identical(hash(target),actual),file.remove(target))
}
main()
