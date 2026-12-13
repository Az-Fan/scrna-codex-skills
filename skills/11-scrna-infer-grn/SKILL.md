---
name: 11-scrna-infer-grn
description: Infer regulons and activity with GRNBoost2, cisTarget and AUCell using scRNA-seq raw counts or reviewed metacells.
---

# Infer regulatory networks

Validate species, genome, motif resources, raw counts and sample boundaries. Review metacell purity and membership before inference. Keep input hashes and prepared state. Use the supported combined action only for an already specified design. Report regulons as inferred associations.

## Execution

- [infer](../../modules/17-scrna-infer-grn/GUIDE.md) · [config](../../modules/17-scrna-infer-grn/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
