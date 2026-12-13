---
name: 03-scrna-preprocess-and-cluster
description: Diagnose regression and integration needs, benchmark batch correction, cluster scRNA-seq, review resolutions or redraw an existing UMAP.
---

# Preprocess and cluster

For an existing embedding, read the cluster module's references/umap-review.md and use its scripts/review_umap.R only. For new work, inspect QC, biological replicates, condition and technical metadata first. Use the cluster decision guide. Test a technical covariate only when its effect persists within relevant biological groups. Avoid treating animal IDs as known batches.

Use benchmark when comparison is warranted or requested. Propose methods and diagnostics, include an uncorrected baseline, and report confounding or insufficient evidence. Never force correction from visual mixing alone. Use cluster for preprocessing, candidate scans and finalization. Respect explicit stepwise review. In guided mode, reuse confirmed parameters and pause at resolution selection. Automatic selection requires explicit authorization.

## Execution

- [benchmark](../../modules/05-scrna-benchmark-integration/GUIDE.md) · [config](../../modules/05-scrna-benchmark-integration/references/config.example.json)
- [cluster](../../modules/06-scrna-preprocess-and-cluster/GUIDE.md) · [config](../../modules/06-scrna-preprocess-and-cluster/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --stage STAGE --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
