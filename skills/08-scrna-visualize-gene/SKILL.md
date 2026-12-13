---
name: 08-scrna-visualize-gene
description: Plot target genes in existing single-cell embeddings and sample summaries, optionally highlighting existing differential results.
---

# Visualize genes

Reuse expression layers and reductions. Preserve the complete default plot set. Only for an explicit limited request set the remaining plots.* flags false in a fresh config. Inspect plot_status.tsv. Keep the complete DE background and use sample-level evidence for group comparisons. Never start new normalization or DE to fill a missing plot.

## Execution

- [plot](../../modules/15-scrna-visualize-gene/GUIDE.md) · [config](../../modules/15-scrna-visualize-gene/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
