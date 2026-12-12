# Score normalized RNA on the full cell set, independently of test subsampling.
marker_evidence <- function(expression, labels, samples, markers, min_cells = 10L) {
  ids <- colnames(expression)
  stopifnot(length(ids)>0, !anyDuplicated(ids), !anyDuplicated(rownames(expression)),
            identical(names(labels), ids), identical(names(samples), ids),
            !anyNA(labels), !anyNA(samples), all(nzchar(trimws(samples))),
            all(markers$gene %in% rownames(expression)), all(markers$cluster %in% labels))
  labels <- as.character(labels)
  samples <- as.character(samples)
  groups <- split(seq_along(ids), samples)
  result <- markers[c("cluster","gene","pct.1","pct.2","p_val_adj")]
  result$logFC <- markers[[intersect(c("avg_log2FC","avg_logFC"),names(markers))[1]]]
  result$pct_diff <- result$pct.1 - result$pct.2
  result$auc <- result$median_sample_delta <- NA_real_
  result$eligible_samples <- result$positive_samples <- 0L
  # Bounded dense blocks avoid densifying the whole transcriptome.
  genes <- unique(as.character(result$gene))
  by_gene <- split(seq_len(nrow(result)), as.character(result$gene))
  for (block in split(genes, ceiling(seq_along(genes)/64))) {
    values <- as.matrix(expression[block,,drop=FALSE])
    for (gene in block) {
      v <- values[gene,]
      if (any(!is.finite(v)) || any(v<0)) stop("Expected nonnegative normalized RNA")
      ranks <- rank(v, ties.method="average")
      for (j in by_gene[[gene]]) {
        inside <- labels == as.character(result$cluster[j])
        n <- sum(inside)
        if (n==0 || n==length(v)) stop("Invalid one-versus-rest contrast")
        result$auc[j] <- (sum(ranks[inside])-n*(n+1)/2)/(as.double(n)*(length(v)-n))
        delta <- vapply(groups,function(i) {
          hit <- inside[i]
          if (min(sum(hit),sum(!hit)) < min_cells) return(NA_real_)
          mean(v[i[hit]]>0)-mean(v[i[!hit]]>0)
        },numeric(1))
        delta <- delta[is.finite(delta)]
        result$eligible_samples[j] <- length(delta)
        result$positive_samples[j] <- sum(delta>0)
        if (length(delta)) result$median_sample_delta[j] <- median(delta)
      }
    }
  }
  for (metric in c("logFC","pct_diff","auc")) {
    result[[paste0("rank_",metric)]] <- ave(result[[metric]],result$cluster,
      FUN=function(x)rank(-x,ties.method="min",na.last="keep"))
  }
  result
}
