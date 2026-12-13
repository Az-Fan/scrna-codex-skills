# Run with the annotation environment from repository root.
suppressPackageStartupMessages(library(Seurat))
source("toolkit/R/qc_overlay.R")
scratch <- tempfile()
dir.create(scratch)
path <- file.path(scratch, "parent.rds")
status <- system2(file.path(R.home("bin"), "Rscript"),
                  c("tests/fixtures/create_fixture.R", file.path(scratch, "single.rds"), path))
stopifnot(status == 0)
obj <- readRDS(path)
ids <- colnames(obj)
tab <- data.frame(n_genes = seq_along(ids), cell_type = "do not import", row.names = ids)
tsv <- file.path(scratch, "metrics.tsv")
write.table(tab[rev(ids), , drop = FALSE], tsv, sep = "\t", quote = FALSE, col.names = NA)
dir.create(file.path(scratch, "_provenance"))
jsonlite::write_json(list(parent_sha256 = digest::digest(file = path, algo = "sha256"),
                          metadata_sha256 = digest::digest(file = tsv, algo = "sha256")),
                     file.path(scratch, "_provenance/qc_binding.json"), auto_unbox = TRUE)
joined <- attach_qc(obj, tsv, path)
stopifnot(inherits(try(attach_qc(obj, tsv, file.path(scratch, "single.rds")), silent = TRUE), "try-error"))
stopifnot(identical(unname(joined$n_genes), seq_along(ids)), identical(obj$cell_type, joined$cell_type))
write.table(tab[-1, ], tsv, sep = "\t", quote = FALSE, col.names = NA)
stopifnot(inherits(try(attach_qc(obj, tsv, path), silent = TRUE), "try-error"))
for (mode in c("tables", "object", "matrix", "both")) {
  out <- file.path(scratch, mode)
  cfg <- list(project=list(id="storage"), input=list(object=path),
              metadata=list(sample="sample_label", cell_type="cell_type"),
              subset=list(include=list("Endothelial")), output_dir=out)
  if (mode != "tables") cfg$output <- list(export=mode)
  config <- file.path(scratch, "config.json")
  jsonlite::write_json(cfg, config, auto_unbox=TRUE)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("toolkit/R/analyze_subset.R", config))
  expect <- ids[obj$cell_type == "Endothelial"]
  stopifnot(status == 0, identical(readLines(file.path(out, "barcodes.tsv")), expect),
            file.exists(file.path(out, "subset_counts.mtx")) == (mode %in% c("matrix","both")),
            file.exists(file.path(out, "subset_object.qs")) == (mode %in% c("object","both")))
  if (mode %in% c("object","both"))
    stopifnot(identical(colnames(qs::qread(file.path(out, "subset_object.qs"))), expect))
}
message("PASS storage")
