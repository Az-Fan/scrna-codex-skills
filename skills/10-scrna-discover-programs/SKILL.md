---
name: 10-scrna-discover-programs
description: Discover expression programs from raw scRNA-seq counts with cNMF, evaluate ranks and export consensus programs.
---

# Discover programs

Check raw UMI provenance, population, sample coverage, gene detection and rank choices. Use discovery with review for exploratory rank selection. When consensus ranks are already specified the existing run action can execute both stages. Keep discovery binding, stability diagnostics and reusable spectra.

## Execution

- [discover](../../modules/16-scrna-discover-programs/GUIDE.md) · [config](../../modules/16-scrna-discover-programs/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
