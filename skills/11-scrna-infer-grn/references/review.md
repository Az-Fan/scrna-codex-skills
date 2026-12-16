# Reviewing a completed GRN

Run commands from the analysis project using the entry skill's absolute script paths. Use Python with NumPy, pandas, SciPy, NetworkX >=2.8 for modules and Matplotlib >=3.6 for figures. Run a dry check, inspect sample IDs, coverage and contrast direction, then append `--execute`. Paths resolve from the working directory. The new directory receives a manifest, tables and RESULTS.md on success. Preserve incomplete runs separately.

```json
{
  "core": "grn/core",
  "metadata": "cell_map.tsv",
  "output_dir": "grn/review/_data",
  "tasks": ["specificity", "effects", "variance", "modules", "targets"],
  "contrasts": {"late_early": {"late": 1, "early": -1}},
  "genes": ["Klf2"],
  "min_cells": 20,
  "group_order": ["early", "late"]
}
```

Run from the project with the installed entry.

```bash
entry="$HOME/.codex/skills/11-scrna-infer-grn/scripts"
python3 "$entry/review.py" --config REVIEW.json
# After checking the design and coverage
python3 "$entry/review.py" --config REVIEW.json --execute
python3 "$entry/review_figures.py" grn/review/_data
```

When there are exactly two clusters, the activity panel displays up to two high-RSS regulons per cluster with higher mean activity there. Sample-standardized row scores cannot reach 1 with two observations. This display rule does not test differential activity.

Use only requested tasks and replace example values. Metadata is a TSV with unique cell_id, sample_id (independent animal or donor), condition and cluster for every scored cell. Use a common condition label for an ungrouped dataset. Map custom names in core metadata via core_columns, e.g. {"sample_id":"donor"}. Confirm species, identifier system, genome, motif windows and frozen gene set releases against the inference config. Keep evidence provenance and hashes. Do not mix orthologs or use cells as replicates.

- All tasks report sample means for all cells and each cluster. Optional weight_columns maps additional scope names to nonnegative metadata columns, with zeros excluding cells. For fixed composition use reference proportion divided by cell count for each sample and stratum. Check for absent strata first. Low flags mark Kish effective size below min_cells. Small strata remain descriptive and need sensitivity analysis.
- specificity reports pooled and equal-sample mean RSS (1 minus square root of base-2 Jensen-Shannon divergence of AUC and cluster membership). Check coverage and sample means because RSS depends on prevalence. Figure 1 shows within-regulon standardized means from eligible samples and labels eligible sample counts. Inspect all clusters in tables if a panel has no representatives.
- effects takes nonzero group coefficients summing to zero. Use +1 and -1 for a difference, +1,-1,-1,+1 for a complete independent 2 by 2 interaction, or centered numeric times divided by their sum of squares for an equal-group slope (omit zero coefficients). Report group trajectories separately. Never infer missing combinations or pair independent animals. A stable contrast keeps direction on every one-sample deletion. Welch-Satterthwaite tests start at min_replicates (at least 3 per contributing group), with BH over all finite tests. Review missing strata and low coverage before interpreting. Use a separate donor-aware model for repeated measures, batch confounding or covariate adjustment. Figure 2 selects up to three largest absolute stable effects per contrast within focus (default all), capped at 12. If none are stable it shows the first six as context.
- variance gives descriptive sequential cell-level sums of squares for condition, sample within condition, cluster, then residual. This is order-dependent and cell-count weighted. Do not interpret it as TF causal contribution.
- modules computes sc06 CSI from Pearson correlations of eligible sample-cluster means, averaging the fraction of other correlations below each pair across the two endpoints. Average-linkage cut defaults to csi_cut 0.9. Separately, seed 777 Louvain runs on the undirected sum of positive TF-to-TF weights. Directed out-degree within the full network ranks hubs per community. Isolates are not evidence of hubs.
- targets accepts genes and/or query_gmt in the inference namespace. Query coverage and overlap use all retained inference genes as background. Multiple-gene sets receive upper-tail hypergeometric screening and global BH. A single target is a lookup. No overlap is inconclusive. This queries the pruned network only and does not run a fresh promoter motif scan.
- functional requires scores (TSV, unique cell_id subset and numeric columns), program_gmt (matching names and genes), original core count files, and optional numeric metadata covariates. Supply cNMF usages and their top genes, or pathway scores and frozen gene lists. Compare original AUCell associations with a sensitivity proxy that removes shared genes from each regulon. Positive counts receive descending average ranks, weighted by max(0, 1 - (rank - 1)/limit), limit = round(rank_fraction × all genes), default 0.05. Undetected genes score zero. Require min_remaining (10) targets and 10 positive cells. This proxy differs from AUCell and does not refit cNMF. Inspect coverage. Correlate ranks after residualizing ranked covariates within sample, pooled and per cluster (min_association_cells 30). Report median, valid n and agreement. Repeated cells cannot supply between-animal uncertainty.
- Render once with scripts/review_figures.py REVIEW_DIR. Figure 3 uses link_scope (default pooled), min_support (4), at least 75% direction agreement and concordance with original median. It shows up to 18 programs and 18 regulons by maximum supported absolute association. Optional gsea is a TSV with program and unique task_id per program plus NES and adjusted p. Match scope and contrast before interpretation. This inner join uses existing enrichment results. Neither correlations nor overlapping target lists prove direct regulation.

Review sample-level effects alongside cluster specificity, quality-matched and composition-standardized estimates. Mark data-driven screens as exploratory. Retain full tables and freeze any selected candidates before external validation.

Optional `--selection selection.json` for the figure command freezes the display only. Use regulons (ordered exact names for panels 2 and 3), programs (ordered panel 3 names), and sensitivity (up to two extra sample activity scopes in panel 2). Document why you selected them. Keep tables unfiltered and avoid mixing a subset association with whole-population GSEA.
