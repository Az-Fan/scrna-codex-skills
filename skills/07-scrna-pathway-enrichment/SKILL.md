---
name: 07-scrna-pathway-enrichment
description: Run ORA or GSEA on complete differential results or distill existing scRNA pathway tables into a focused multi-comparison overview, animal scores and leading-edge evidence.
---

# Pathway enrichment

Default to compact presentation with English scientific figure labels. Keep the narrative in the requested language. Read [compact review](COMPACT.md) for existing tables and presentation settings. Reuse prior testing where possible. Name the primary population and comparison directions, separate discovery from question-driven rows, and retain nonsignificant and missing terms. Lead with one biological finding and one limitation. Link the overview first. Keep full tables, audit and optional detailed plots in supporting material.

- Existing GSEA results use `python3 scripts/run.py --stage compact --config CONFIG.json`. This never invokes testing. Validate first, then append `--execute` for a fresh output directory.
- New testing follows [enrichment](../../modules/12-scrna-run-pathway-enrichment/GUIDE.md) and its [config](../../modules/12-scrna-run-pathway-enrichment/references/config.example.json). Use `python3 scripts/run.py --config CONFIG.json` then append `--execute`. Set compact.population for multiple populations before execution. Preserve explicit user requests, the environment, approvals and test provenance. The public runner keeps detailed plots and adds a compact report when possible. Set compact.enabled to false for detailed plots alone or ORA-only tasks.
- Interpretations alone do not require regeneration. For additional review families consult only the relevant guide. Keep version, mapping, filtering, uncertainties and empty results visible. Never infer causality or physiological function from enrichment alone.

## Key figures

Keep 00_导航.html and 00_关键图.pdf inside the calculation directory when available. These are generated after successful execution. The offline page groups original plots by task. Ghostscript enables PDF assembly and previews. With multiple tasks, use the task groups and avoid choosing an arbitrary primary result. For separate runs sharing a stage root, call python3 scripts/figure_index.py STAGE_ROOT --spec SPEC.json after completing all analyses. Provide title, summary, main (a list of relative figure path, label and reading hint triples), tables (relative path and label pairs) and optional groups (relative folder to label). Keep the scientific outputs and provenance intact. Use --compact for an existing compact report. Indexing does not redo analysis.

## Visual results

For exploratory work, open 00_Matrix.pdf first when present. Prefer compact matrices, sample-level effects, group sizes and consistency across independent samples. Keep simple findings brief. Use existing dense panels for QC, markers, composition, program usage, TF activity and trajectory trends. Show task limitations and distinguish sensitivity runs from independent replication. Skip volcano, MA, redundant top-DE heatmaps and per-database enrichment plots by default. Use the matrix and PCA. Ask before dropping additional outputs. Report any matrix generation warning. Reserve publication styling for explicit requests.

For a **new** analysis, set `output_dir` to a dedicated stage path ending in `/_data` (for example `results/COHORT/STAGE/_data`). This is the real, complete calculation directory. The parent is the reading view, with numbered plots and a short RESULTS.md. Keep existing paths for old runs and explicit user paths. Keep separate cohorts separate. Read downstream objects, approval files, review records and exact hashes from the real directory. Never relocate a reviewed run. Reuse its original path when continuing an action.

Lead with the numbered figures. Read the full report, review flags and limitations before interpretation. Add concise interpretation to the response. Use sample-level evidence and label exploratory analyses. Preserve all original plots, tables, objects, logs and existing review gates. Ask the user before dropping any outputs or when their relevance is uncertain. Grouping for display does not authorize deletion. Technical outputs stay under the calculation directory.

For multiple independent configs of one module and cohort, use STAGE/_data/RUN_NAME for each output, then run `python3 modules/MODULE/scripts/visual_delivery.py STAGE/_data --runs RUN_A RUN_B` with the actual module and all relevant run names. Use the same path rules for custom compact.out.
