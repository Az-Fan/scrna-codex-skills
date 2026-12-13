---
name: 04-scrna-cell-annotation
description: Find cluster markers, review cell identity evidence, apply approved scRNA-seq annotations or extract a labeled population for reanalysis.
---

# Annotate cells and export subsets

Explain existing markers before recomputing. Inspect the reference population, detection, fold change, AUC and sample support. Use markers for discovery or its existing-table plotting mode. Use annotate with workflow.action=prepare_review for a proposal. Only use apply_confirmed after actual approval bound to the exact review and decisions. Keep the original labels, review hashes and cleanup safeguards.

For annotation evidence, reuse existing marker tables. Use subset independently for population extraction. Its default is tables. When the next consumer needs a Seurat input, choose output.export=object. Choose matrix for MTX and both only for distinct consumers. Check barcodes and sample counts. Send subset QC to 02 and independent reclustering to 03.

## Execution

- [markers](../../modules/07-scrna-find-cluster-markers/GUIDE.md) · [config](../../modules/07-scrna-find-cluster-markers/references/config.example.json)
- [annotate](../../modules/08-scrna-annotate-cells/GUIDE.md) · [config](../../modules/08-scrna-annotate-cells/references/config.example.json)
- [subset](../../modules/09-scrna-export-subset/GUIDE.md) · [config](../../modules/09-scrna-export-subset/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --stage STAGE --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
