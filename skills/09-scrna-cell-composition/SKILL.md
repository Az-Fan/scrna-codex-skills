---
name: 09-scrna-cell-composition
description: Describe cell proportions, diagnose composition imbalance or test replicated differential abundance with scCODA, Milo or sccomp.
---

# Cell composition and abundance

For percentages, composition figures, hierarchical denominators or batch summaries use describe. For an explicit inference question use test. Validate the denominator, replication, pairing, design and comparison first. Retain zeros, report untestable populations and distinguish captured proportions from absolute tissue abundance. Reuse compatible sample count tables across tasks.

## Execution

- [describe](../../modules/14-scrna-visualize-cell-composition/GUIDE.md) · [config](../../modules/14-scrna-visualize-cell-composition/references/config.example.json)
- [test](../../modules/13-scrna-test-cell-abundance/GUIDE.md) · [config](../../modules/13-scrna-test-cell-abundance/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --stage STAGE --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
