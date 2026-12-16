---
name: scrna-trajectory
description: "Inspect scRNA-seq state continuity, infer conditional pseudotime or branching, or test splicing kinetics. Use for diffusion maps, PAGA, Slingshot, DPT, principal curves, Palantir, RNA velocity, scVelo, 拟时序 or 细胞状态转化. Accepts Seurat exports, locked PCA tables or H5AD."
---

# Single-cell trajectories

Start with the scientific question. Distinguish connectivity, ordering, endpoint probability, short-term kinetics and changes in captured abundance. Keep approved cells and annotations intact. Use existing sample IDs, metadata and a documented representation. Reuse a completed result for interpretation or replotting. Check provenance and limitations before interpreting arrows.

1. Read [inputs and commands](references/workflow.md). Inspect donor coverage, group sizes, correction history, depth, mitochondrial fraction and any batch or condition confounding. Use original PCs or another justified latent representation. Never build a trajectory on a display UMAP alone.
2. Default to **unrooted** Diffusion Map, PAGA and a maximum-weight forest. Vary neighborhood size and compare within-sample graphs. Check sensitivity to preprocessing. For Slingshot topology and exploratory curve overlays, follow [Slingshot review](references/slingshot.md) after the graph run. Weak connectivity, missing intermediate states or strong sample effects justify reporting unresolved direction. A two-node spanning tree is not independent evidence of continuity.
3. Read [directed analyses](references/direction.md) before ordering. For an independently supported origin, run DPT and repeat with alternative root cells from separate donors. Add a progressive principal curve for a single path, or Palantir for branching hypotheses with supported endpoints. Avoid choosing a root from the same feature used to claim progression. Do not transfer example roots, bone marrow labels or treatment order. For scVelo require actual raw spliced and unspliced layers. Never turn a total count matrix into pseudo-layers.
4. Dry-run the exact config, then append --execute in a fresh output folder. On failure preserve partial results and diagnose. Inspect sample coverage, finite values, edges, representation sensitivity and agreement before interpreting. For feature trends use scripts/trends.py. For replicated changes in abundance use the separate 09-scrna-cell-composition test workflow with Milo and an explicit denominator.
5. Lead with one English scientific PDF and a short report in the user's language. State which animals support the observation, what changes under sensitivity checks, and which assumptions determine direction. Distinguish transcriptional state from lineage conversion and pseudotime from elapsed time.

## Visual results

For exploratory work, open 00_Matrix.pdf first when present. Prefer compact matrices, sample-level effects, group sizes and consistency across independent samples. Keep simple findings brief. Use existing dense panels for QC, markers, composition, program usage, TF activity and trajectory trends. Show task limitations and distinguish sensitivity runs from independent replication. Skip redundant panels. Ask before dropping additional outputs. Report any matrix generation warning. Reserve publication styling for explicit requests.

For a **new** analysis, set `output` to a dedicated stage path ending in `/_data` (for example `results/COHORT/STAGE/_data`). This is the real, complete calculation directory. The parent is the reading view, with numbered plots and a short RESULTS.md. Keep existing paths for old runs and explicit user paths. Keep separate cohorts separate. Read downstream objects, approval files, review records and exact hashes from the real directory. Never relocate a reviewed run. Reuse its original path when continuing an action.

Lead with the numbered figures. Read the full report, review flags and limitations before interpretation. Add concise interpretation to the response. Use sample-level evidence and label exploratory analyses. Preserve all original plots, tables, objects, logs and existing review gates. Ask the user before dropping any outputs or when their relevance is uncertain. Grouping for display does not authorize deletion. Technical outputs stay under the calculation directory.
