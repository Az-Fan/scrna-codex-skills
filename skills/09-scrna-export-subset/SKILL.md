---
name: 09-scrna-export-subset
description: Select configured labels from a Seurat RDS/QS object and export an auditable derivative subset with barcodes, metadata, summaries, provenance and optional counts or Seurat object. Use to hand a focused population to QC review, reclustering, annotation, integration benchmarking, or differential analysis; do not use this exporter as if it performed those downstream analyses.
---

# Export scRNA Subset

Create one auditable handoff without modifying the parent object.

## Workflow

1. Confirm the source object, formal annotation column, exact inclusion labels, sample field, and output directory.
2. Create a config from [references/config.example.json](references/config.example.json).
3. Dry-run `scripts/run.py --config <config>` and verify the resolved labels and paths.
4. Execute with `--execute`.
5. Pass the matching parent and barcodes or requested derivative to the appropriate downstream skill; subset-specific QC thresholds, integration, clustering, marker detection, and annotation remain separate decisions.

If export may exceed 10 minutes or outlive the remote session, read [references/long-running-execution.md](references/long-running-execution.md) and launch the confirmed command with `scripts/run_in_tmux.py`.

## Outputs

Always write subset_metadata.tsv, subset_summary.tsv, barcodes.tsv and the run manifest. Matrix export adds subset_counts.mtx and features.tsv. Object export adds subset_object.qs.

## Guardrails

- Stop when no cell matches or required labels are missing.
- Preserve raw counts, complete selected-cell metadata, cell order, features, and barcodes.
- Do not write labels back to the parent object.
- Do not claim that export alone performed reanalysis.
- Avoid additional full-object copies outside the one derivative handoff object.

## Result organization

Keep primary figures, complete scientific tables, and review decisions directly accessible. Store execution manifests, session information, logs, and workflow state under `_provenance/`; do not list them as primary results. Read [references/output-layout.md](references/output-layout.md) when configuring outputs, locating legacy records, or adding custom plots and diagnostics.

Result handoff: start with `<output_dir>/RESULTS.md` from the execute runner. It links scientific deliverables and reports current run status and limitations; follow [output-layout.md](references/output-layout.md) for retained results and technical records.

Figure output: select one format per run, default PDF; follow [figure-output.md](references/figure-output.md). Never automatically export both PDF and PNG.

## Storage

Default output.export=tables. Choose object for a Seurat consumer, matrix for an MTX consumer, both only when two consumers require both formats. Reconstruct from the same parent in barcodes.tsv order.

Prefer keyed TSV or TSV.gz for new metadata. Record parent identity, parameters, software and seeds needed for replay. Verify unique IDs and alignment before reuse. Keep caches separate from deliverables. Preserve existing files unless cleanup is authorized and reconstruction verified.
