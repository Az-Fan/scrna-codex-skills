---
name: 07-scrna-find-cluster-markers
description: Identify differential marker genes across existing Seurat clusters with FindAllMarkers and produce complete, ranked, annotation-ready marker tables, cluster summaries, and a marker dot plot. Use after clustering and before cell-type annotation when comparing clusters, selecting positive or bidirectional markers, or auditing whether every cluster has usable markers; do not use for condition-level differential expression across biological samples.
---

# Find scRNA Cluster Markers

Treat cluster markers as annotation evidence, not final cell-type labels.

## Workflow

1. Confirm that the input is a clustered Seurat object and select normalized expression; permit in-memory log-normalization only when the configured assay lacks a data layer.
2. Choose the assay and either a metadata cluster column or the active identities.
3. Check that at least two non-missing groups exist and record their cell counts.
4. Run `Seurat::FindAllMarkers` with explicit test, direction, detection, fold-change, and adjusted-significance settings.
5. Preserve the complete result table. Rank markers within each cluster and extract a configurable top-marker table.
6. Review marker yield per cluster and the dot plot before using the results for annotation.
7. Pass marker evidence to an annotation workflow without writing biological labels into the object.

## Evidence for broad annotation

For normalized nonnegative RNA with a verified biological sample field, enable reporting.marker_evidence=true and set metadata.sample for annotation-oriented runs. Keep the original ranking and inspect marker_evidence.tsv alongside it. For existing results source marker_evidence.R and call marker_evidence(expression, labels, samples, markers) with normalized genes by cells and named vectors in cell order. Keep this separate from plot_existing. Missing replicate IDs limit conclusions to pooled evidence.

Compare within-cluster descending logFC, detection difference and tie-aware one-versus-rest AUC on returned markers. Inspect adjusted significance separately. AUC uses all cells even when the test was subsampled. AUC near 0.5 gives weak discrimination. Review canonical lineage genes directly across clusters even when absent from the returned table. Report eligible sample counts (at least ten cells on each side), positive within-sample detection differences and their median. Flag sparse support and pooled versus within-sample disagreement. Check sibling populations, ambient expression and cycling separately. Respect a broad-only request. Focus further review on the requested lineage and keep uncertain states separate.

## Guardrails

- Use cluster-level marker testing for discovery and annotation support only. Use a replicated pseudobulk workflow for condition-level biological claims.
- Do not run on integrated assay values unless the selected method explicitly supports the intended interpretation; prefer normalized RNA or SCT expression.
- Keep negative markers when they are requested; absence can be informative for distinguishing related cell types.
- Do not silently omit clusters with no passing markers. Retain them in the summary with a zero marker count.
- Treat tiny clusters, sample-specific clusters, and stress, cell-cycle, ambient-RNA, or doublet signatures as review flags rather than automatic cell types.

Read [references/marker-interpretation.md](references/marker-interpretation.md) before interpreting or handing markers to annotation.

## Single-page overview

Produce exactly one primary figure, `top_marker_dotplot.pdf`, with clusters in columns and marker genes in rows, grouped by their source cluster. Default to top4 adjusted-significant markers per cluster; preserve complete and top20 tables independently. Keep all clusters on one page. Export only the run-selected format, default PDF. Scale page height to the number of marker rows while retaining readable text. Repeated genes in different source blocks reuse identical expression values. Keep zero-marker clusters visible and do not invent expression for them.

To redraw without recomputing markers, set `workflow.action=plot_existing` and `input.markers` to a complete prior marker table. This branch requires existing normalized data, writes only the figure, selected-marker table and provenance, and leaves marker tables and the source object unchanged. Existing authorization to redraw is sufficient. Read [references/single-page-overview.md](references/single-page-overview.md) for configuration and plot semantics.

## Execution

Copy [references/config.example.json](references/config.example.json), set the input and grouping fields, and run `scripts/run.py --config <config>` to validate and write a plan manifest. Review the manifest, then rerun with `--execute`. The executor reads but does not save changes to the input object and writes full markers, ranked top markers, a per-cluster summary, a dot plot, and a run manifest.

If execution may exceed 10 minutes, has uncertain duration, or could outlive the remote session, read [references/long-running-execution.md](references/long-running-execution.md) and launch the confirmed `--execute` command with `scripts/run_in_tmux.py`. Keep validation and dry runs in the foreground.

## Result organization

Keep primary figures, complete scientific tables, and review decisions directly accessible. Store execution manifests, session information, logs, and workflow state under `_provenance/`; do not list them as primary results. Read [references/output-layout.md](references/output-layout.md) when configuring outputs, locating legacy records, or adding custom plots and diagnostics.

## Fixed figures

Read [references/figure-style.md](references/figure-style.md) before plotting or configuring figure outputs. Use the single-page overview layout with PDF by default and deterministic colours. Preserve the existing figure families listed in [references/figure-catalog.md](references/figure-catalog.md); do not choose new chart styles on each run.

Result handoff: start with `<output_dir>/RESULTS.md` from the execute runner. It links scientific deliverables and reports current run status and limitations; follow [output-layout.md](references/output-layout.md) for retained results and technical records.

Figure output: select one format per run, default PDF; follow [figure-output.md](references/figure-output.md). Never automatically export both PDF and PNG.

## Storage

Deliver marker tables once. Reuse them for evidence and plot-only revisions without serializing expression data.

Prefer keyed TSV or TSV.gz for new metadata. Record parent identity, parameters, software and seeds needed for replay. Verify unique IDs and alignment before reuse. Keep caches separate from deliverables. Preserve existing files unless cleanup is authorized and reconstruction verified.
