# Compare embeddings on fixed biological strata. All fits include an intercept.
assess_covariates <- function(spaces, metadata, sample, population, metrics, min_cells = 50L) {
  ids <- rownames(metadata)
  stopifnot(length(spaces) > 0, !is.null(names(spaces)), all(nzchar(names(spaces))),
            !anyDuplicated(names(spaces)), length(ids) > 0, !anyDuplicated(ids),
            all(c(sample, population) %in% names(metadata)), min_cells >= 3,
            is.data.frame(metrics), ncol(metrics) > 0, all(vapply(metrics, is.numeric, logical(1))),
            setequal(ids, rownames(metrics)), length(unique(vapply(spaces, ncol, integer(1)))) == 1L)
  for (field in c(sample, population)) {
    if (anyNA(metadata[[field]]) || any(!nzchar(trimws(metadata[[field]])))) stop("Missing stratum ID")
  }
  metrics <- metrics[ids, , drop = FALSE]
  groups <- split(seq_along(ids), list(metadata[[sample]], metadata[[population]]), drop = TRUE)
  results <- list()
  for (method in names(spaces)) {
    space <- spaces[[method]]
    stopifnot(is.matrix(space), ncol(space)>0, !anyDuplicated(rownames(space)),
              setequal(ids, rownames(space)), all(is.finite(space)))
    space <- space[ids, , drop = FALSE]
    for (i in groups) {
      y <- scale(space[i, , drop = FALSE], scale = FALSE)
      total <- sum(y^2)
      for (key in names(metrics)) {
        x <- metrics[[key]][i]
        status <- if (length(i) < min_cells) "small" else if (any(!is.finite(x))) "missing" else if (total == 0 || diff(range(x)) == 0) "constant" else "ok"
        fraction <- explained <- rho <- pc <- NA_real_
        if (status == "ok") {
          fit <- lm.fit(cbind(1, x), y)
          fraction <- 1 - sum(fit$residuals^2) / total
          explained <- fraction * total / (length(i) - 1)
          correlations <- suppressWarnings(cor(x, y, method = "spearman"))
          pc <- which.max(abs(correlations))
          rho <- correlations[pc]
        }
        results[[length(results)+1L]] <- data.frame(method, sample=metadata[[sample]][i[1]],
          population=metadata[[population]][i[1]], n=length(i), metric=key, status,
          variance_fraction=fraction, explained_variance=explained, peak_pc=pc, peak_rho=rho)
      }
    }
  }
  do.call(rbind, results)
}
