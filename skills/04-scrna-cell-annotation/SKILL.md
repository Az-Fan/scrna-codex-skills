---
name: 04-scrna-cell-annotation
description: Find cluster markers, review cell identity evidence, apply approved scRNA-seq annotations or extract a labeled population for reanalysis.
---

# Annotate cells and export subsets

Explain existing markers before recomputing. Inspect the reference population, detection, fold change, AUC and sample support. Use markers for discovery or its existing-table plotting mode. Use annotate with workflow.action=prepare_review for a proposal. Only use apply_confirmed after actual approval bound to the exact review and decisions. Keep the original labels, review hashes and cleanup safeguards.

For annotation evidence, reuse existing marker tables. Use subset independently for population extraction. Its default is tables. When the next consumer needs a Seurat input, choose output.export=object. Choose matrix for MTX and both only for distinct consumers. Check barcodes and sample counts. Send subset QC to 02 and independent reclustering to 03.

## Visual results

For exploratory work, open 00_Matrix.pdf first when present. Prefer compact matrices, sample-level effects, group sizes and consistency across independent samples. Keep simple findings brief. Use existing dense panels for QC, markers, composition, program usage, TF activity and trajectory trends. Show task limitations and distinguish sensitivity runs from independent replication. Skip volcano, MA, redundant top-DE heatmaps and per-database enrichment plots by default. Use the matrix and PCA. Ask before dropping additional outputs. Report any matrix generation warning. Reserve publication styling for explicit requests.

For a **new** analysis, set `output_dir` to a dedicated stage path ending in `/_data` (for example `results/COHORT/STAGE/_data`). This is the real, complete calculation directory. The parent is the reading view, with numbered plots and a short RESULTS.md. Keep existing paths for old runs and explicit user paths. Keep separate cohorts separate. Read downstream objects, approval files, review records and exact hashes from the real directory. Never relocate a reviewed run. Reuse its original path when continuing an action.

Lead with the numbered figures. Read the full report, review flags and limitations before interpretation. Add concise interpretation to the response. Use sample-level evidence and label exploratory analyses. Preserve all original plots, tables, objects, logs and existing review gates. Ask the user before dropping any outputs or when their relevance is uncertain. Grouping for display does not authorize deletion. Technical outputs stay under the calculation directory.

For multiple independent configs of one module and cohort, use STAGE/_data/RUN_NAME for each output, then run `python3 modules/MODULE/scripts/visual_delivery.py STAGE/_data --runs RUN_A RUN_B` with the actual module and all relevant run names. Use the same path rules for custom compact.out.

## Execution

- [markers](../../modules/07-scrna-find-cluster-markers/GUIDE.md) · [config](../../modules/07-scrna-find-cluster-markers/references/config.example.json)
- [annotate](../../modules/08-scrna-annotate-cells/GUIDE.md) · [config](../../modules/08-scrna-annotate-cells/references/config.example.json)
- [subset](../../modules/09-scrna-export-subset/GUIDE.md) · [config](../../modules/09-scrna-export-subset/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --stage STAGE --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
