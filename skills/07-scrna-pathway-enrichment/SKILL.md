---
name: 07-scrna-pathway-enrichment
description: Run ORA or GSEA on complete differential results or review and replot existing GO, KEGG, Reactome or Hallmark enrichment tables.
---

# Pathway enrichment

Distinguish interpretation, table-only review, figure regeneration and new testing. Reuse the source table for review. Check species, release, identifier coverage, direction, ranking and eligible universe. Preserve complete result tables, empty results and interpretation limits.

## Execution

- [enrich](../../modules/12-scrna-run-pathway-enrichment/GUIDE.md) · [config](../../modules/12-scrna-run-pathway-enrichment/references/config.example.json)

Read only the selected guide for execution. Paths and legacy numbers inside it refer to execution modules. Run module-specific helpers from that module. Reuse explicit choices and a known safe layout. Ask only about unresolved decisions, conflicting paths or missing authority.

From the installed entry, validate with `python3 scripts/run.py --config CONFIG.json`, then append `--execute` within scope. Keep the existing environment, outputs, approvals and provenance. Use the module guidance for long jobs. Default to one PDF format, keep all eligible outputs, and check RESULTS.md and limitations.
