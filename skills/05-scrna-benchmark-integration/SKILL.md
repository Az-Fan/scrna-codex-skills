---
name: 05-scrna-benchmark-integration
description: Run a configurable scRNA-seq batch-correction benchmark from a Seurat object, comparing selected methods and parameter grids against a required uncorrected baseline across user-selected batch variables, biological-conservation metrics, and diagnostic plots. Use when choosing among Harmony, Seurat RPCA, scVI, scANVI, BBKNN, or supplied embeddings; diagnosing batch effects; testing parameter sensitivity; or auditing overcorrection without treating UMAP mixing as sufficient evidence.
---

# Benchmark scRNA Integration

Compare only explicitly selected methods and parameters. Always retain `none` as the uncorrected baseline.
The default Python is the registered integration `scvi` environment, shared by execution and dependency checks. Read [references/compatibility.md](references/compatibility.md) when changing the environment root or interpreter.

## Workflow

1. Inspect assays, reductions, metadata, cell counts, batch sizes, biological labels, and condition-batch confounding.
2. Ask the user to select methods, method parameters, batch variables, biological labels, metrics, plots, and optional gene programs. Never infer batch fields from sample names.
3. Create a project-local JSON config from [references/config.example.json](references/config.example.json).
4. Run `scripts/run.py --config <config>` to validate and write the execution manifest. Resolve every error before execution.
5. Run `scripts/run.py --config <config> --execute`. Keep cells, feature space, dimensions, neighbor settings, and seeds comparable across scenarios.
6. Review `recommendation_status.json`, method status, and skipped-metric tables before interpreting scores. An unresolved decision is a valid benchmark outcome, not permission to rank by an ad hoc substitute metric.
7. Report batch removal and biological conservation separately. Recommend a method only with explicit tradeoffs and intended downstream use.

If execution may exceed 10 minutes, has uncertain duration, or could outlive the remote session, read [references/long-running-execution.md](references/long-running-execution.md) and launch the confirmed `--execute` command with `scripts/run_in_tmux.py`. Keep validation and dry runs in the foreground.

Read [references/benchmark-criteria.md](references/benchmark-criteria.md) for method semantics, metric requirements, scoring, and output interpretation.

## Selection rules

- Treat every method-parameter combination as a named scenario.
- Run Harmony, RPCA, scVI, scANVI, or BBKNN only when selected. Allow precomputed embeddings when a method was run elsewhere.
- Evaluate each configured `metadata.batch_variables` separately; do not collapse distinct technical effects into one synthetic batch.
- Require a trustworthy biological label for label-dependent conservation metrics. Skip unavailable metrics with a recorded reason.
- Generate only configured plots. Keep UMAP, marker, and program-retention plots diagnostic rather than ranking evidence by themselves.
- Accept optional user-supplied gene programs; do not embed tissue-specific marker sets in the generic workflow.

## Guardrails

- Detect perfect or near-perfect batch-condition confounding before correction. Do not reward removal of confounded biology.
- Leave the recommendation unresolved when all requested ranking metrics are unavailable or batch is perfectly confounded with condition. Diagnostic UMAPs and user-added surrogate metrics do not silently replace the configured benchmark contract.
- Never use integrated values as raw counts for differential expression or pseudobulk testing.
- Do not compare a graph-only representation as if it were an ordinary latent embedding; flag BBKNN and similar methods accordingly.
- Do not declare a winner from one aggregate score. Show component metrics and a batch-versus-biology tradeoff view.
- Preserve raw counts, the input object, the uncorrected representation, configuration, seeds, package versions, and method failures.

## Result organization

Keep primary figures, complete scientific tables, and review decisions directly accessible. Store execution manifests, session information, logs, and workflow state under `_provenance/`; do not list them as primary results. Read [references/output-layout.md](references/output-layout.md) when configuring outputs, locating legacy records, or adding custom plots and diagnostics.

Result handoff: start with `<output_dir>/RESULTS.md` from the execute runner. It links scientific deliverables and reports current run status and limitations; follow [output-layout.md](references/output-layout.md) for retained results and technical records.

Figure output: select one format per run, default PDF; follow [figure-output.md](references/figure-output.md). Never automatically export both PDF and PNG.

## Storage

Keep embeddings, metrics and decisions. Set output.save_object=true for an R checkpoint or output.keep_exchange_counts=true for a persistent exchange matrix only if required. Both default to false.

Prefer keyed TSV or TSV.gz for new metadata. Record parent identity, parameters, software and seeds needed for replay. Verify unique IDs and alignment before reuse. Keep caches separate from deliverables. Preserve existing files unless cleanup is authorized and reconstruction verified.
