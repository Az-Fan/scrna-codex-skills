# Slingshot topology review

Run after scripts/run.py on a single connected component with at least five usable multiscale diffusion axes. Use a fresh output directory, then the sample field, then one or more completed result directories with distinct basenames. Use the same sample column in each. This optional helper uses exploratory partitions for moderately sized data (at least 160 cells). It leaves formal labels intact.

```bash
Rscript "$SKILL/scripts/slingshot.R" review sample_id baseline sensitivity
```

Requires Slingshot, TrajectoryUtils, princurve, SingleCellExperiment, DelayedMatrixStats and igraph. Tested with R 4.4.3, Bioconductor 3.20 and Slingshot 2.14.0. On the original workstation the following environment selects the tested installation.

```bash
r="$HOME/projects/sc06/07-trajectory/.pixi/envs/default"
export R_LIBS_USER="$HOME/.local/share/scrna-trajectory/R-bioc320:$r/lib/R/library:$HOME/projects/scrna_envs/04-grn/.pixi/envs/default/lib/R/library"
"$r/bin/Rscript" "$SKILL/scripts/slingshot.R" review sample_id baseline sensitivity
```

Inspect COMPLETE.txt before using results. Each run uses the first five multiscale diffusion coordinates and K-means (seed 42, 25 starts) at 4, 6 and 8 centers. Check nodes, edges, support and paths across partitions. Node IDs are local. Compare matched cell sets and shared animal support, never label numbers alone. Nodes with too few cells for covariance estimation stop the run.

At six centers the helper also fits simultaneous principal curves. curves.tsv has ordered coordinates, arc.tsv has per-cell arc lengths (NA outside a path), and weights.tsv contains lineage weights. Slingshot chooses a computational origin. Use these paths as undirected geometry only. Never claim fate, a root or chronological change from the automatic orientation. Inspect coverage of each segment in individual animals. Where geometry is unstable, map features onto nodes and report uncertainty instead of pooling branch orders or testing directional trends. Independent rooting evidence is required for DPT or biological ordering.
