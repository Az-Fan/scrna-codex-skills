---
name: 01-scrna-standardize-input
description: Standardize 10x matrices, H5 or Seurat inputs and map samples, barcodes and features for scRNA-seq. Use before QC when input identity or format needs work.
---

# Standardize input

Reuse a verified standard input when its mappings and source still match. Inspect raw count orientation, barcode uniqueness, feature identifiers and sample metadata. Resolve ambiguous biological labels before comparing conditions. Keep source values and feature mapping intact.

## Execution

- [standardize](GUIDE.md) · [config](references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
