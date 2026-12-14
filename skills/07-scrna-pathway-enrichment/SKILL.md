---
name: 07-scrna-pathway-enrichment
description: Run ORA or GSEA on complete differential results or distill existing scRNA pathway tables into a focused multi-comparison overview, animal scores and leading-edge evidence.
---

# Pathway enrichment

Default to compact presentation with English scientific figure labels. Keep the narrative in the requested language. Read [compact review](COMPACT.md) for existing tables and presentation settings. Reuse prior testing where possible. Name the primary population and comparison directions, separate discovery from question-driven rows, and retain nonsignificant and missing terms. Lead with one biological finding and one limitation. Link the overview first. Keep full tables, audit and optional detailed plots in supporting material.

- Existing GSEA results use `python3 scripts/run.py --stage compact --config CONFIG.json`. This never invokes testing. Validate first, then append `--execute` for a fresh output directory.
- New testing follows [enrichment](../../modules/12-scrna-run-pathway-enrichment/GUIDE.md) and its [config](../../modules/12-scrna-run-pathway-enrichment/references/config.example.json). Use `python3 scripts/run.py --config CONFIG.json` then append `--execute`. Set compact.population for multiple populations before execution. Preserve explicit user requests, the environment, approvals and test provenance. The public runner makes the compact report by default. Set compact.enabled to false for the original detailed plots or ORA-only tasks.
- Interpretations alone do not require regeneration. For additional review families consult only the relevant guide. Keep version, mapping, filtering, uncertainties and empty results visible. Never infer causality or physiological function from enrichment alone.
