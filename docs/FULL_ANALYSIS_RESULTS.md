# Full CellPhoneDB v2.0.0-Inspired Analysis: Results Audit

**Scope:** completed full-dataset analysis output audit. The analysis was not rerun, and no output, source experiment, or database record was changed. These are transcript-expression-based, hypothesis-generating results. They do not establish physical cell communication, clinical significance, or clinical predictions.

## Execution verification

- Checkpoint stage: **complete**; completed permutations: **1,000** of **1,000**.
- Random seed: **42**; database: **v2.0.0**; checkpoint includes database SHA-256 `0aa51e571d75a9beb08be0cfa6c46e205730879f02a0921377c9cc29b617dc16`.
- Full-data configuration: metadata cell limit, gene limit, interaction limit, target-gene list, and selected-interaction list are all unset. Checkpoint flags mark no development-only cell/gene/interaction subset. The analysis summary likewise reports all development-only flags false.
- Statistical configuration: 10% expression threshold, FDR alpha 0.05, and all v2.0.0 interaction records in coverage. Method remains **CellPhoneDB-inspired**, not statistically equivalent to official CellPhoneDB v2.
- Checkpoint output progress records **1,429,504 rows**, byte offset **272,006,689**, equal to the score CSV size. The final row identifier is `1429503`.

### Output files and purposes

| File | Purpose / audit result |
|---|---|
| `analysis_checkpoint.json` | Completed state, seed, permutations, configuration, RNG and input/database identity, row and byte progress. |
| `analysis_summary.json` | Run configuration and aggregate coverage/significance counts. |
| `interaction_coverage.csv` | One row per v2 database interaction with mapping, subunit, direction, and expression-threshold flags. |
| `interaction_scores.csv` | Complete directed interaction-by-sender/receiver result table (**1,429,504 rows**). |
| `significant_interactions.csv` | Export of score rows with adjusted p-value below 0.05 (**28,143 rows**). |
| `preprocessed/cell_ids.json` | Ordered cell IDs used for the saved preprocessing matrix. |
| `preprocessed/database_gene_ids.json` | Ordered gene identifiers corresponding to matrix rows. |
| `preprocessed/database_gene_expression.npz` | Sparse processed expression matrix used by analysis. |
| `preprocessed/expression_summary.csv` | Cell-type/gene expression summaries and mapping information. |
| `preprocessed/expression_coverage.json` | Cell, gene mapping, normalization, threshold, seed, and alignment metadata. |

All listed files exist and were readable. The temporary SQLite staging database is **not retained**: the bounded runner removes it after writing the final CSVs. Direct post-run SQLite-to-CSV comparison is therefore unavailable. Instead, checkpoint staged/output row counts, CSV file byte offset, and the significant export were cross-checked: filtering `interaction_scores.csv` at adjusted p-value <0.05 reproduces the significant export exactly, including row identities.

## Dataset and database coverage

- Cells processed: **64,734**, with strict barcode alignment recorded as true.
- Genes in the input matrix: **31,764 unique gene identifiers**; the expression summary includes **31,764 genes x 32 cell types**. Of these, **955** map to the CellPhoneDB v2 Ensembl gene universe and were used for database-targeted scoring.
- Cell types: **32**, all represented in metadata. `annotation` was the cell-type field.
- Database interactions in coverage: **1,396**.
- Interactions with both partners and all required subunits available: **1,358**.
- Eligible mapped and direction-resolvable interactions: **1,000**.
- Incomplete gene/subunit mappings: **38** interactions. A further **358** fully mapped interactions were direction-ambiguous and unavailable for directed scoring.

## Results

- Directed sender-receiver cell-type combinations: **1,024** ordered combinations (**32 x 32**).
- Total directed interaction rows: **1,429,504** (all 1,396 records expanded across ordered cell-type pairs).
- Rows passing the expression threshold / with valid empirical p-values: **40,745** rows across **475 unique interactions**. Separately, the interaction-level coverage table marks **475** interactions as passing in at least one applicable cell-type context.
- Significant at BH-FDR <0.05: **28,143 rows**.
- Significant at BH-FDR <0.01: **26,732 rows**.
- Unique ligand-receptor pairs with at least one significant directed result: **475**.

Unavailable and below-threshold rows retain null expression or p-value fields according to status; these nulls are not zero-expression measurements. Among populated numeric values, no NaN or infinity was found. Empirical and adjusted p-values were all finite and within [0,1]. There are **0** missing interaction identifiers and **0** duplicate interaction/sender/receiver keys. Coverage has **0** missing IDs and **0** duplicate IDs. No expected cell type is empty.

## Top 20 directed results by adjusted p-value

Subunit fields list the complex members used for each side; expressions are normalized/log-transformed complex expression. The score is the project arithmetic-mean expression score, not a probability.

| sender_cell_type   | receiver_cell_type   | ligand   | receptor               | ligand_subunits   | receptor_subunits   |   ligand_expression |   receptor_expression |   interaction_expression_score |   empirical_p_value |   adjusted_p_value | database_interaction_id   |
|:-------------------|:---------------------|:---------|:-----------------------|:------------------|:--------------------|--------------------:|----------------------:|-------------------------------:|--------------------:|-------------------:|:--------------------------|
| SCT                | DC1                  | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.0734662 |                      0.0785724 |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | Endo (f)             | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.106922  |                      0.0953003 |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | Endo (m)             | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.107821  |                      0.0957498 |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | MO                   | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.119918  |                      0.101798  |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | Plasma               | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.095595  |                      0.0896368 |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | Tcells               | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.1304    |                      0.107039  |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| SCT                | dM3                  | IL27     | IL27 receptor          | Q14213;Q8NEV9     | Q6UWB1;P40189       |           0.0836786 |             0.151704  |                      0.117691  |         0.000999001 |         0.00163235 | CPI-CC09BCDA08E           |
| DC1                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.313182  |             0.224849  |                      0.269016  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| DC2                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.231106  |             0.224849  |                      0.227978  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| Granulocytes       | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.368913  |             0.224849  |                      0.296881  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| ILC3               | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.252155  |             0.224849  |                      0.238502  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| MO                 | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.156302  |             0.224849  |                      0.190576  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dM1                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           2.34728   |             0.224849  |                      1.28606   |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dM2                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.45858   |             0.224849  |                      0.341715  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dM3                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.371146  |             0.224849  |                      0.297998  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dNK p              | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.238146  |             0.224849  |                      0.231498  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dNK1               | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.19867   |             0.224849  |                      0.21176   |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dNK2               | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.17477   |             0.224849  |                      0.19981   |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dNK3               | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.184632  |             0.224849  |                      0.204741  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |
| dS2                | EVT                  | P01584   | IL1 receptor inhibitor | P01584            | P27930;Q9NPH3       |           0.190586  |             0.224849  |                      0.207718  |         0.000999001 |         0.00163235 | CPI-CS008C9D6E5           |

## Profiling time interpretation

The profile **945.850 seconds** for sparse-cache construction and **62.662 seconds** for bounded analysis measure different sequential stages. The cache build occurs during preprocessing, before the CLI resets its analysis timer and calls the bounded scorer. The bounded-analysis timer covers the statistical analysis/output stage, not the earlier full raw-file cache construction. Thus 62.662 seconds is not the end-to-end run time; cache construction took about 15.1 minutes and must be added to later preprocessing/output work. This is consistent with `run_analysis.py`, which prepares expression first and starts a new timer immediately before `run_interaction_analysis_bounded`.

## Interpretation and limitations

These outputs quantify transcript-level expression patterns under the project expression score and label-permutation procedure. They are hypothesis-generating evidence only. Transcript abundance does not demonstrate protein abundance, ligand secretion, receptor binding, spatial proximity, or functional signaling. Statistical significance is not proof of physical communication and is not a clinical prediction. Cells from the same fetus may be dependent, and database/mapping gaps and the project-specific permutation method limit inference.



