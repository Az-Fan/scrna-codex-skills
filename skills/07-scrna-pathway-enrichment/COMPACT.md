# Compact review

Use a project config with output_dir pointing to the completed run. Paths are relative to the working directory. Add the following top-level object, replacing the example names. For a new test omit table and leave out unset options.

```json
{
  "output_dir": "path/to/run",
  "compact": {
    "population": "cap01",
    "comparisons": ["D8_C8", "D14_D8", "D20_D14"],
    "columns": {"D8_C8":"8 vs control", "D14_D8":"14 vs 8", "D20_D14":"20 vs 14"},
    "focus": {"GO_BP:GOBP_VASODILATION":"Vasodilation"},
    "core_comparison":"D14_D8",
    "go_graph":"work/go.tsv",
    "source":"Record species, IDs, database release and annotation source",
    "wang":0.7, "jaccard":0.5, "limit":16, "db_cap":8, "fdr":0.05
  }
}
```

## Inputs and outputs

Use the full enrichment_all_comparisons.tsv, or point compact.table at a full TSV or TSV.GZ in the same schema. Use a fresh compact.out (default output_dir/compact). Never pass compact.table for new tests. Python needs pandas, numpy and matplotlib. The default is the 05-pathway_program cnmf environment and DejaVu Sans. Override compact.python or compact.font where needed. Confirm one tested population per view and preserve comparator identity. Narrow wide designs to a declared comparison panel. Check status tables before interpreting missing values.

For GO BP prepare the graph once via the existing annotation environment with `Rscript scripts/go_graph.R work/go.tsv`. Keep the .meta file and graph snapshot together. Record unresolved versions explicitly. Supply compact.go_graph to enable Wang similarity. Only exact GO IDs or unique normalized GO BP term names qualify. The graph uses is-a weight 0.8 and part-of 0.6. No graph or unresolved terms receive core overlap handling alone. Preserve all database-specific tests, including ORA, in supplement. Avoid combining identifier systems.

1. **Overview** uses NES and within-test FDR. Group within database, ordered by minimum FDR, then number of significant comparisons and stable ID. Compare each candidate to representatives only across common significant same-sign comparisons with leading edges. Group if Wang or median leading-edge Jaccard reaches threshold. Keep all assignments. Prioritize Hallmark then Reactome then BP, cycling through themes with up to three representatives per theme. Check keyword themes and override via compact.themes and compact.labels keyed by DATABASE:ID. Focus rows are designated separately (up to eight) and retained even when absent. Missing has a dash. Asterisks indicate FDR at or below the chosen cutoff. No new test is performed.
2. **Animal dynamics** requires compact.animals with counts (raw TSV, gene then sample columns), gmt (database to matching symbol GMT path), groups (ordered label to list of independent sample IDs), reference_groups (number of initial groups excluded from connecting lines), terms (up to six exact keys), and optional exclude (gene regex). Use matched species and frozen release. Exclude unwanted features before per-sample CP10k. Use log1p and gene-wise sample SD across all displayed animals. Retain nonconstant genes detected in at least max(2, floor(n/2)) animals and average their z scores, requiring min_genes (default five). This descriptive score can differ from NES. Omit if counts or matched sets are unavailable.
3. **Contribution matrix** uses one core_comparison and at most five significant core_terms (default strongest displayed discoveries). Use comparisons/task_id/standardized_input_table.tsv and enrichment/{gene_id_mapping,gsea_ranked_genes}.tsv. Supply Entrez leading edges, SYMBOL mapping and optional compact.programs list of program/gene TSVs already filtered to a declared rank. Use shared genes first then absolute signed rank statistic, up to four new genes per pathway. Tables retain all selected leading edges, original effects and unmapped IDs. Unavailable evidence is reported without manufacturing a panel.

Review the rendered PDFs and tables. Include a short project-specific interpretation via compact.summary (list of paragraphs) after checking direction, mapping and sample limits. Archive the config, inputs and graph metadata. Test results and animal scores have different estimands. Use the compact report as the primary link and keep other populations and ORA accessible in supplement.

## Figure style

Use English scientific titles and gene set names by default. Preserve database IDs in tables, italicize gene symbols, and keep interpretation in the report. Set figure_title, figure_labels and core_labels for publication-specific text. All label overrides are keyed by DATABASE:ID. The table fields labels and focus can remain in the report language. Set columns and animals.labels to declare contrasts and groups explicitly. Specify overview_note, animal_note, core_note and stat_label when design or ranking context is needed. Use Wald terminology only for verified Wald statistics. Printed values retain their sign. The overview scale saturates at ±3 NES and the contribution matrix at ±6 ranking units.
