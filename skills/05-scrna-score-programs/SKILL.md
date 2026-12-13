---
name: 05-scrna-score-programs
description: Score known gene sets or pathway activity in single cells with UCell, AUCell, VISION, AddModuleScore or PROGENy. For de novo discovery use cNMF.
---

# Score programs

Verify species, identifier mapping, assay, method-specific input layer and coverage. Prefer frozen resources and record missing signatures. Preserve task matrices and grouped summaries. Enable derivative object export or caching only for a known consumer. Use biological replicates for disease-level claims.

## Execution

- [score](../../modules/10-scrna-score-programs/GUIDE.md) · [config](../../modules/10-scrna-score-programs/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
