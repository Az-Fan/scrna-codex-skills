args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript analyze_subset.R config.json")
script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]); source(file.path(dirname(normalizePath(script_file)), "runtime.R"))
config <- read_skill_config(args[[1]])
if (!requireNamespace("Seurat", quietly = TRUE)) stop("Package 'Seurat' is required")
obj <- load_scrna_object(cfg_get(config, "input.object", required = TRUE), "auto")
sample_col <- cfg_get(config, "metadata.sample", required = TRUE); type_col <- cfg_get(config, "metadata.cell_type", required = TRUE)
assert_metadata(obj, c(sample_col, type_col)); include <- unlist(cfg_get(config, "subset.include", required = TRUE))
missing_labels <- setdiff(include, as.character(obj[[]][[type_col]]))
if (length(missing_labels)) stop("Requested subset labels are absent: ", paste(missing_labels, collapse = ", "))
keep <- rownames(obj[[]])[obj[[]][[type_col]] %in% include]
if (!length(keep)) stop("Subset selection matched zero cells")
mode <- cfg_get(config, "output.export", "tables")
if (!is.character(mode) || length(mode) != 1L || !mode %in% c("tables", "object", "matrix", "both"))
  stop("output.export must be tables, object, matrix or both")
out <- prepare_output(config)
md <- obj[[]][keep, , drop = FALSE]
md$cell_id <- keep
md <- md[, c("cell_id", setdiff(names(md), "cell_id")), drop = FALSE]
artifacts <- file.path(out, c("subset_metadata.tsv", "subset_summary.tsv", "barcodes.tsv"))
utils::write.table(md, artifacts[1], sep = "\t", quote = FALSE, row.names = FALSE)
summary <- as.data.frame(table(sample = md[[sample_col]], selected_label = md[[type_col]]))
utils::write.table(summary, artifacts[2], sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(keep, artifacts[3])
if (mode != "tables") {
  sub <- subset(obj, cells = keep)
  stopifnot(identical(colnames(sub), keep))
  if (mode %in% c("matrix", "both")) {
    counts <- get_raw_counts(sub)
    stopifnot(identical(colnames(counts), keep))
    Matrix::writeMM(counts, file.path(out, "subset_counts.mtx"))
    writeLines(rownames(counts), file.path(out, "features.tsv"))
    artifacts <- c(artifacts, file.path(out, c("subset_counts.mtx", "features.tsv")))
  }
  if (mode %in% c("object", "both")) {
    path <- file.path(out, "subset_object.qs")
    save_scrna_object(sub, path)
    artifacts <- c(artifacts, path)
  }
}
write_run_manifest(config, "09-scrna-export-subset", out, artifacts, paste("export", mode))
