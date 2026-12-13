# Export scRNA Subset

Create one auditable handoff without modifying the parent object.

## Workflow

1. Verify the source object, formal annotation column, exact inclusion labels, sample field, and output directory.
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

## Storage

Default output.export=tables. Choose object for a Seurat consumer, matrix for an MTX consumer, both only when two consumers require both formats. Reconstruct from the same parent in barcodes.tsv order.
