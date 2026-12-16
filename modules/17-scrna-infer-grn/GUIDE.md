# Infer GRN and score regulons

Produce a traceable TF-target network, motif-supported regulons and aligned single-cell activity. GRNBoost2 importance is a predictive association weight; motif support and AUC do not establish causal regulation or TF protein activity.

## Workflow

1. Verify the QC-filtered input, population scope, sample column, species, genome and identifiers. Require uncorrected raw RNA counts. Do not infer scope from sc06's mouse/EC example or silently change populations.
2. Read [references/grn-contract.md](references/grn-contract.md), then adapt [references/config.example.json](references/config.example.json). Locate existing TF lists, motif annotations and cisTarget ranking databases; explicitly match their species/genome/identifier declarations. Do not download or install resources during analysis.
3. Select `inference.mode=metacell` with a reviewed `metacell.column`, or explicitly select `single_cell`. Metacell memberships are split by biological sample and configured cell type, then raw counts are summed. Use module 06 to generate candidate high-resolution clustering if memberships do not yet exist; resolution review and clustering are not duplicated here.
4. Run `scripts/check_dependencies.py --config <config>` and `scripts/run.py --config <config>` to review the resolved runtimes. Default `workflow.action=prepare` with `--execute` exports input, memberships, size/purity audits and resource coverage, then waits for input review.
5. After review, set `action=infer` and document `workflow.review_reason` in the same output/config. Prepared input, resources, parameters and package versions must match. If the user has already chosen the full input/membership/parameters, `action=run` performs all core stages directly. Read [references/long-running-execution.md](references/long-running-execution.md) for the bundled tmux runner.
6. Run GRNBoost2 → cisTarget motif pruning → regulon export → AUCell on the original single cells. Inspect complete `task_status.tsv`, resource/regulon coverage and the sample summary. Preserve all regulon names, target weights and motif context. One declared minimum regulon size applies to both exported and scored regulons.
7. Deliver `RESULTS.md` and `handoff.json`. Inference ends here. If downstream analysis is requested, use the entry skill review guide with a new output directory.

## Constraints

- Preserve source objects and cell IDs. Matrix orientation is declared; duplicate gene IDs, mismatched metadata, negative/non-integer counts and zero-count cells stop execution.
- Keep inference-unit aggregation separate from activity: metacells infer the network; AUCell scores every original cell with the full original gene universe.
- Record low coverage, constant genes and regulons excluded by size. Empty motif-supported results are a reported failure, not permission to relax thresholds automatically.
- Sample summaries are descriptive. Cells are not biological replicates; no condition-level significance or causal TF claims are produced.
- Prepared/native artifacts stay under `_provenance/`; source data are unchanged. Existing inference results are preserved and parameter experiments use new output directories.

## Storage

Preserve inference-unit membership, regulons, activity and required inference state. Reuse the same expression input across runs when hashes and cell order agree.

For large input on Linux with pySCENIC 0.12.1, optionally set `grn.backend` to `linux_fork` before preparation. This uses an isolated CLI process and inherited read-only inputs. Use one BLAS and OpenMP thread per worker. The default `standard` retains the upstream CLI. Changing the backend invalidates a prepared binding.
