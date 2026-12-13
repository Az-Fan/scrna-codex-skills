# Only transfer QC fields. Preserve parent labels and barcode spelling.
attach_qc <- function(obj, path, parent = NULL) {
  binding <- file.path(dirname(path), "_provenance", "qc_binding.json")
  if (file.exists(binding)) {
    record <- jsonlite::read_json(binding)
    if (is.null(parent) ||
        !identical(record$parent_sha256, digest::digest(file = parent, algo = "sha256")) ||
        !identical(record$metadata_sha256, digest::digest(file = path, algo = "sha256")))
      stop("QC metadata or parent differs from the recorded 02 input/output")
  } else {
    warning("No QC binding found. Verify legacy table provenance before relying on barcode matching")
  }
  tab <- utils::read.delim(path, row.names = 1, check.names = FALSE,
                           colClasses = "character", quote = "", na.strings = NULL)
  ids <- colnames(obj)
  if (anyDuplicated(ids) || !setequal(ids, rownames(tab)) || anyDuplicated(names(tab)))
    stop("QC metadata must match parent barcodes one-to-one with unique columns")
  allowed <- c("n_genes", "n_UMIs", "mito_frac", "chrY_frac", "nuclear_frac",
               "ambient_frac_decontx", "doublet_score", "phase", "s_score",
               "g2m_score", "hbb_score", "is_HQ")
  cols <- intersect(allowed, names(tab))
  if (!length(cols)) stop("No QC columns found")
  for (key in cols) obj[[key]] <- type.convert(tab[ids, key], as.is = TRUE)
  obj
}
