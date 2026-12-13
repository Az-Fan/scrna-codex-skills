---
name: 12-scrna-prioritize-perturbation
description: Rank scRNA-seq cell types by condition separability with Augur and audit replicate and batch coverage.
---

# Prioritize perturbation responses

Report eligibility, sample support, fold scores, subsample means and ranking uncertainty. Keep low-coverage populations visible. Cell-level cross-validation does not establish donor-held-out generalization. The native fold table records scores, without individual training or test cell assignments.

## Execution

- [prioritize](../../modules/18-scrna-prioritize-perturbation/GUIDE.md) · [config](../../modules/18-scrna-prioritize-perturbation/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
