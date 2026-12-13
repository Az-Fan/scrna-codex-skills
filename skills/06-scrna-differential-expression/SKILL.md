---
name: 06-scrna-differential-expression
description: Run replicated scRNA-seq differential expression and pseudobulk contrasts, including population-specific designs. For annotation markers use the annotation entry.
---

# Differential expression

Build a contrast preview from metadata first. Check direction, independent animals, pairing, confounding and population coverage. Do not treat cells as independent animals. Keep skipped tasks and limitations visible. Hand off complete test results to enrichment. Preserve legacy combined workflows on request.

## Execution

- [de](../../modules/11-scrna-run-differential-analysis/GUIDE.md) · [config](../../modules/11-scrna-run-differential-analysis/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
