---
name: 02-scrna-quality-control
description: Calculate, review or apply approved scRNA-seq QC for Seurat or STARsolo data, including artificial doublet scores and optional DecontX. Use for QC plots, thresholds or filtering.
---

# Quality control

For existing results, read the QC summary first. Use review alone for plots. Check losses by animal and condition, including lineage signals when revisiting a subset. Keep uncertain cells flagged until evidence supports exclusion. Distinguish the doublet caller from the expected recovery rate. Preserve the project's caller and avoid repeating filtering.

For Seurat, guided runs calculation and review only. Supply a plan JSON with calculate and review paths relative to the plan. Use the same object and sample field, distinct outputs and review input.qc_metadata pointing to the calculation metadata.tsv.gz. Use calculate alone for STARsolo. Reuse the parent with its QC table and binding for review and filter.

Run filter only for an explicitly approved decision table. For new approvals pin approval.decision_sha256. Check expected retained count, exact barcode membership and provenance. Never turn a suggested threshold or a completed guided run into approval.

## Visual results

For exploratory work, open 00_Matrix.pdf first when present. Prefer compact matrices, sample-level effects, group sizes and consistency across independent samples. Keep simple findings brief. Use existing dense panels for QC, markers, composition, program usage, TF activity and trajectory trends. Show task limitations and distinguish sensitivity runs from independent replication. Skip volcano, MA, redundant top-DE heatmaps and per-database enrichment plots by default. Use the matrix and PCA. Ask before dropping additional outputs. Report any matrix generation warning. Reserve publication styling for explicit requests.

For a **new** analysis, set `output_dir` to a dedicated stage path ending in `/_data` (for example `results/COHORT/STAGE/_data`). This is the real, complete calculation directory. The parent is the reading view, with numbered plots and a short RESULTS.md. Keep existing paths for old runs and explicit user paths. Keep separate cohorts separate. Read downstream objects, approval files, review records and exact hashes from the real directory. Never relocate a reviewed run. Reuse its original path when continuing an action.

Lead with the numbered figures. Read the full report, review flags and limitations before interpretation. Add concise interpretation to the response. Use sample-level evidence and label exploratory analyses. Preserve all original plots, tables, objects, logs and existing review gates. Ask the user before dropping any outputs or when their relevance is uncertain. Grouping for display does not authorize deletion. Technical outputs stay under the calculation directory.

For multiple independent configs of one module and cohort, use STAGE/_data/RUN_NAME for each output, then run `python3 modules/MODULE/scripts/visual_delivery.py STAGE/_data --runs RUN_A RUN_B` with the actual module and all relevant run names. Use the same path rules for custom compact.out.

## Execution

- [calculate](../../modules/02-scrna-calculate-qc-metrics/GUIDE.md) · [config](../../modules/02-scrna-calculate-qc-metrics/references/config.example.json)
- [review](../../modules/03-scrna-review-qc/GUIDE.md) · [config](../../modules/03-scrna-review-qc/references/config.example.json)
- [filter](../../modules/04-scrna-apply-qc-filter/GUIDE.md) · [config](../../modules/04-scrna-apply-qc-filter/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --stage STAGE --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.

For guided QC use `--stage guided` with [this plan](references/guided.example.json).
