# Run scRNA Differential Analysis

Choose the statistical unit before choosing the test. Treat positive log2 fold change as numerator greater than denominator.

## Workflow

1. Inspect the Seurat metadata and confirm sample, condition, population, assay, species, gene identifier type, comparison direction, and covariates.
2. Copy [references/config.example.json](references/config.example.json) and define one comparison or a `comparisons` array.
3. Set `population.mode` to `all` for batch analysis or `selected` with explicit labels. Omit `metadata.population` only for a whole-object comparison.
4. Run `scripts/run.py --config <config>` without `--execute`. Review the manifest and validation messages.
5. Review the sample-by-population audit, replication, pairing, confounding, and model formula using [references/statistical-design.md](references/statistical-design.md).
6. Rerun with `--execute`. Let each population-by-comparison task complete, skip, or fail independently.
7. Inspect `task_status.tsv`, full result tables, sample-level plots, and limitations before interpreting genes.
8. Prefer handing the complete result table to `12-scrna-run-pathway-enrichment`. The legacy `differential_and_enrichment` mode remains available so existing combined calculations and outputs are not lost.

If execution may exceed 10 minutes, has uncertain duration, or could outlive the remote session, read [references/long-running-execution.md](references/long-running-execution.md) and launch the confirmed `--execute` command with `scripts/run_in_tmux.py`. Keep validation and dry runs in the foreground.

## Modes

- Use `pseudobulk_deseq2` by default for formal condition comparisons with biological replicates.
- Use `seurat_wilcox`, `seurat_mast`, or `seurat_lr` only for explicit cell-level exploration; report `inference_level=cell_level_exploratory`.
- Use `analysis.stage=differential` for the primary DE-only workflow.
- `analysis.stage=differential_and_enrichment` is retained as a compatibility mode and uses the same established enrichment implementation as module 12.

## Guardrails

- Never treat cells as independent biological replicates for formal condition claims.
- Never use integrated assay values as pseudobulk counts; select a raw-count RNA-like assay and explicitly declare `analysis.counts_source.kind=raw_umi` or `raw_read`. SCT corrected counts are also prohibited. Integer validation alone does not authenticate count origin; record the user declaration and, when supplied, comparison with an original reference object.
- Stop formal inference for rank-deficient designs, samples mapped to multiple conditions, nonconstant sample covariates, or insufficient independent samples.
- Use only supported additive designs with an intercept and the condition as an independent main effect. Interaction, transformed, expanded and no-intercept formulas require a future explicit estimand/contrast interface and are rejected. Follow the strict numeric boundaries in [statistical-design.md](references/statistical-design.md).
- Preserve every returned gene. Use thresholds to annotate `Up`, `Down`, `NS`, `Filtered`, `Effect_unavailable`, or `Not_tested`, not to truncate the full table.
- Default the ORA universe to genes eligible for the corresponding adjusted-P test (`multiple_testing_eligible=true`); require an explicit `enrichment.universe_mode=tested` to include independently filtered genes. Keep identifier mapping and unmapped genes auditable.
- Prefer sample-level normalized expression for formal heatmaps and PCA. Treat cell-level plots as descriptive.
- Do not overwrite the input Seurat object.

Read [references/input-output-contract.md](references/input-output-contract.md) for fields, outputs, task statuses, and compatibility notes.

## Fixed figures

Volcano, MA, pseudobulk PCA, top-DE heatmap, and batch DEG-summary figures use the fixed `paper_v1` theme: white background, stable condition colours, readable subtitles, and PDF by default. Read [references/figure-style.md](references/figure-style.md) for the output-format and colour-map contract.

## Storage

Keep contrast tables, design, sample-level counts and necessary diagnostic transforms. Share those across plots without copying cell-level objects.
