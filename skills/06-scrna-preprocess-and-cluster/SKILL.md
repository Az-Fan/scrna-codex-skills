---
name: 06-scrna-preprocess-and-cluster
description: Preprocess and cluster an already filtered Seurat scRNA-seq object with evidence-guided selection of covariates, batch correction and clustering parameters, with configurable normalization, cell-cycle scoring, covariate regression, fixed-resolution clustering, and optional Harmony. Use after QC filtering and before marker detection or annotation, when comparing selected preprocessing choices without automatically choosing one, or to review an existing UMAP and sample representation without recomputing embeddings.
---

# Preprocess and Cluster scRNA-seq

Use the existing project environment. Never install, create, or update an environment.

## Review an existing UMAP

For a plotting-only request, use [references/umap-review.md](references/umap-review.md) and the bundled `scripts/review_umap.R`. Reuse the declared embedding and cluster column; do not run preprocessing or request a preprocessing workflow choice for this branch. The workflow-selection and resolution gates below apply to preprocessing/clustering; plotting-only review needs the object, sample/cluster fields, reduction and output directory. After fixed-resolution clustering or guided resolution confirmation, the main executor also writes the labelled cluster review, sample highlights, exported colours and complete sample×cluster counts with fractions. These plots describe sample representation, not evidence that batch effects are absent.

## Required conversation

Obtain the Seurat RDS/QS object, assay, sample field, QC status, and explicit output directory. Require `input.qc_status: filtered | unfiltered`; unfiltered input also requires `input.allow_unfiltered: true` and remains explicitly exploratory.

## Diagnose before recommending a workflow

Honor explicit choices, including requested stepwise review. For an undecided user, inspect the object and existing results first. Read [decision guide](references/decision-guide.md). Give one recommendation, its supporting measurements, the strongest counterargument and the next check. Do not force a blind menu choice. When the user delegates selection, start with the uncorrected baseline. Use the standard runner for execution. For diagnostic advice alone use existing artifacts and report gaps.

Offer standard, cycle regression, selected numeric covariate regression, Harmony with a verified technical field, or combinations as supported by the evidence. Compare two to four scenarios when requested or when the user delegates comparison. Clearly name each proposed variable and scenario before running. Reuse a compatible baseline. Preserve the five numbered legacy choices when explicitly requested (standard, cycle, Harmony, regression plus Harmony, comparison).

Use the requested mode, otherwise default to guided review:

- **1. Guided**: present one consolidated parameter sheet, obtain one confirmation, then run the scan with `clustering.selection: review`. Show the generated resolution UMAP grid, clustree, and stability recommendation, and stop. After the user confirms a resolution, run `workflow.action: finalize_resolution` against the scan object.
- **2. Batch**: collect all parameters once and run through with fixed resolution or `clustering.selection: recommended` when the user explicitly authorizes automatic use of the stability recommendation.

Accept `1` as Guided and `2` as Batch when numbered choices were shown. Do not ask the user to restate an already unambiguous selection.

Do not describe the stability recommendation as a biologically optimal resolution. Keep `recommended_resolution` and `confirmed_resolution` distinct.

### Guided confirmation contract

Guided uses one sheet by default. Explicit requests for stage-by-stage review take precedence. Inspect the object first, resolve safe defaults from the selected workflow and object size, then present all parameters in one compact numbered block:

1. normalization and HVGs;
2. cell-cycle scoring, regression, and Harmony settings;
3. PCA count and downstream dimensions;
4. neighbor `k.param`;
5. resolution scan or fixed-resolution strategy;
6. UMAP settings and seed.

Ask once: `确认以上全部参数即可运行；如需修改，请一次列出项目和新值。` One confirmation authorizes config creation, dependency check, dry-run, and execution of the already selected workflow. Pause between parameters only on explicit request. Do not repeat the parameter confirmation after input inspection unless inspection reveals a concrete incompatibility that changes a value or requires new user authority. If a value must change, report only the affected value, reason, and proposed replacement in one follow-up.

Explain in the consolidated block that all resolution panels share one UMAP and that UMAP parameters do not determine graph clusters.

Before execution, inspect metadata, assays, raw counts, existing reductions, scenario names, and condition-batch confounding. Warn when regression may remove the biology under study or Harmony's batch field is confounded with condition.

## Execution

1. Create a project-local config from [references/config.example.json](references/config.example.json) for batch mode or [references/config.guided.example.json](references/config.guided.example.json) for guided scanning.
2. Run `python3 scripts/check_dependencies.py --pixi-root <registered-root>`, then dry-run `python3 scripts/run.py --config <config>` and verify that the manifest resolves the same exact pixi `Rscript`.
3. Execute only after confirmation with `python3 scripts/run.py --config <config> --execute`.
4. In guided mode, inspect `_provenance/workflow_state.json`. When it reports `awaiting_resolution_confirmation`, present the resolution UMAP grid, clustree availability, stability table, and recommended value, then wait.
5. After explicit confirmation, create a config from [references/config.finalize.example.json](references/config.finalize.example.json) and finalize the selected candidate column in the same output directory without recomputing preprocessing. The validated replacement object atomically replaces the scan object.
6. When comparison mode was explicitly selected, compare scenarios using diagnostics and composition tables; do not select a winner automatically.

If execution may exceed 10 minutes, has uncertain duration, or could outlive the remote session, read [references/long-running-execution.md](references/long-running-execution.md) and launch the confirmed `--execute` command with `scripts/run_in_tmux.py`. Keep dependency checks, dry runs, and guided-mode confirmation pauses in the foreground. Use a new session name for finalization after a guided scan.

Read [references/preprocessing-contract.md](references/preprocessing-contract.md) when defining scenarios or interpreting outputs.
Read [references/input-output.md](references/input-output.md) when validating inputs or handing off artifacts.

## Guarantees

- Run exactly the selected scenario in normal mode.
- Run only authorized comparisons, including delegated scenario selection.
- Treat regression and Harmony as explicit choices, never implicit defaults.
- Preserve raw counts, cell identities, and the input object.
- Use separate reductions, graphs, UMAPs, and cluster columns for every scenario.
- Write only one confirmed final cluster column per scenario, even when multiple candidates were scanned.
- Permit a resolution scan, but never silently promote its recommendation in guided mode.
- Do not compute markers, annotate cells, delete clusters, or filter cells.
- Do not treat regression as a substitute for QC filtering or UMAP mixing as proof of successful integration.

## Result organization

Keep primary figures, complete scientific tables, and review decisions directly accessible. Store execution manifests, session information, logs, and workflow state under `_provenance/`; do not list them as primary results. Read [references/output-layout.md](references/output-layout.md) when configuring outputs, locating legacy records, or adding custom plots and diagnostics.

## Fixed figures

Read [references/figure-style.md](references/figure-style.md) before plotting or configuring figure outputs. Use the bundled paper_v1 templates with PDF by default and deterministic pagination/colours. Preserve the existing figure families listed in [references/figure-catalog.md](references/figure-catalog.md); do not choose new chart styles on each run.

Result handoff: start with `<output_dir>/RESULTS.md` from the execute runner. It links scientific deliverables and reports current run status and limitations; follow [output-layout.md](references/output-layout.md) for retained results and technical records.

Figure output: select one format per run, default PDF; follow [figure-output.md](references/figure-output.md). Never automatically export both PDF and PNG.

## Storage

During stepwise work, record normalization parameters, ranked HVGs, PC variance/loadings, keyed coordinates and resolution assignments. Recompute normalization from counts. Keep expensive graph or PCA caches under work/ only for active review. Use one resumable scan/final checkpoint with output.drop_scale_data=true, preserving workflow state. Do not serialize a Seurat copy per parameter or stage.

Prefer keyed TSV or TSV.gz for new metadata. Record parent identity, parameters, software and seeds needed for replay. Verify unique IDs and alignment before reuse. Keep caches separate from deliverables. Preserve existing files unless cleanup is authorized and reconstruction verified.
