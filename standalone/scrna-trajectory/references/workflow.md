# Input and execution

Use scripts relative to this skill. Data paths resolve from the working directory. Copy [example.json](example.json) into the project and replace fields with actual metadata and reduction provenance. Use one sample per biological replicate. Include the condition field only if each sample maps to one condition.

**Seurat**. Export from an approved subset with an existing reduction. The R environment needs Seurat and, for .qs input, qs. No filtering or re-clustering occurs.

```bash
Rscript "$SKILL/scripts/export_seurat.R" source.qs input pca 30 sample_id cluster condition mito_frac n_UMIs
```

**TSV**. Provide cell_id as a unique string key in both tables. PC columns must be numeric, in component order. Metadata must contain sample and group. Condition and numeric qc columns are optional. Identifiers must match exactly. Samples with ≤ k cells cannot support a local graph at that k. Use meaningful sample sizes and check group coverage per mouse or donor.

**AnnData**. Replace metadata and pcs in input with h5ad and obsm (default X_pca). Retain sample, group and any other metadata field names. Use unique obs_names. Do not mix TSV and H5AD inputs.

Use a Python environment with Scanpy, igraph, anndata, NumPy, SciPy, pandas, scikit-learn, matplotlib and umap-learn. The installed launcher checks TRAJECTORY_PYTHON or the existing 03-integration scvi Pixi profile. A project may specify python or rscript explicitly. No packages are installed on invocation.

```bash
python3 "$SKILL/scripts/run.py" --config project.json
python3 "$SKILL/scripts/run.py" --config project.json --execute
```

The first k is primary. Scanpy receives k + 1 to obtain k non-self neighbors. The same embedding is used to recompute neighbors independently in each sufficiently large sample. mixing.tsv reports the fraction of edges across labels, the random expectation conditional on group sizes and their ratio. Do not compare raw fractions across unbalanced samples without their baselines. Ratios are descriptive. No sample balancing is implicit. connections.tsv stores PAGA v1.2 edge weights and a maximum spanning forest of positive PAGA edges. PAGA weights are not transition probabilities. A forest between cluster nodes differs from a metacell trajectory.

Diffusion coordinates exclude the trivial eigenvector. The multiscale representation adapts sc06's RunDiffusion with weights λ/(1−λ), excluding unstable near-unit values. Use cells.tsv for per-cell results, graphs.tsv and eigenvalues.tsv for connectivity, qc.tsv for pooled and within-sample rank associations, and sample_counts.tsv to check support. Sign and order of axes can differ across runs. Compare neighborhood structure and controls across reductions. Avoid ordering disconnected components together.

The source project sc06 supplied the diffusion scaling, progressive curve concept and sample-level checks. The example's HS_BM_P1 root, marrow endpoints and imputation are excluded. No project paths, raw data or built environments are required for the packaged algorithm code.

## Runtime

Set TRAJECTORY_PYTHON to the desired executable or supply python in the JSON. A local scvi Python 3.12 runtime with JAX and its existing scientific stack was tested with the six additional packages in [optional-py312.txt](optional-py312.txt). These are add-ons, not a complete environment. On other systems use the appropriate environment manager to resolve their dependencies. This installation uses an isolated optional module directory under ~/.local/share/scrna-trajectory/scvi-py312-v1, loaded only with the default Python 3.12 profile. Set TRAJECTORY_ADDONS to a different private dependency directory when needed. The dependencies are not bundled with the skill. Rscript with princurve is only needed for the curve option, and Seurat for the export helper. Pass a full rscript path to select the R installation.
