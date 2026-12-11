# Stage 8: Full-Results Dashboard Integration

## Result source and safeguards

The dashboard selects `results/stage7_full_v2_1000perm/` before prior targeted-development and smoke-test outputs. It is strictly read-only: it reads saved summaries, CSVs, sparse preprocessing artifacts, aligned metadata (`Data/meta_10x.txt`), and CellPhoneDB v2.0.0 gene/complex tables (`Data/database/cellphonedb_v2/`), and never executes biological analysis or model training.

## Overview shown in the dashboard

- **64,734** aligned cells across **Decidua** (36,186), **Placenta** (18,547), and **Blood** (10,001)
- **31,764** input gene identifiers (**955** mapped unambiguously to CellPhoneDB v2 Ensembl IDs)
- **32** cell types from `annotation`
- **CellPhoneDB v2.0.0** (`1,396` curated interactions; `1,358` mapped with subunits; `1,000` direction-resolvable)
- **1,000** permutations with seed **42**
- **28,143** directed interaction rows significant at BH-FDR < 0.05 (`26,732` at the permutation floor `q = 0.001632`)
- **475** unique active ligand–receptor pairs passing the 10% gate and significant in at least one directed pair

Interaction-level counts and directed sender/receiver row counts are plotted in separate panels with explicit unit labels.

## Features

- **Gene-symbol enrichment (`dashboard/data_access.py`)**: Joins verified `gene_name` symbols from `Data/database/cellphonedb_v2/gene_input.csv` alongside original UniProt, Ensembl, and complex identifiers (e.g., `MIF (P14174)`). Ambiguous UniProt mappings (`P01562`, `P16619` without Ensembl disambiguation) remain explicitly tagged as `[ambiguous]`.
- **Overview**: Dataset cards, unit-separated coverage chart, `Decidua`/`Placenta`/`Blood` cell distribution, and top-15 active ligand–receptor table.
- **Cell Explorer**: Compartment-stacked cell counts per annotation, toggle to filter the **955** CellPhoneDB-mapped genes, searchable gene selector with per-cell-type mean/% bars, and default heatmap of the top-20 active mapped genes.
- **Ligand–Receptor Explorer**: Gene-symbol-enriched selectors, quick `q < 0.05` toggle, sender/receiver/FDR/status filters, complex subunit symbol readout, explicit unavailable/below-threshold explanations, and bounded CSV export (≤ 100,000 rows).
- **Communication Network**: Top-N weighted directed network (default Top 40 edges, excluding self-loops from arrows), separate autocrine summary table, selectable 32 × 32 heatmap (`Significant interaction count`, `Mean expression score`, `-log10(min q)` with permutation-floor warning), `Decidua`/`Placenta`/`Blood` primary-compartment matrix, and **CellPhoneDB-style dot plot** with permutation-floor caveat.
- **Model Comparison**: Separate historical ANN/CNN results for all six architectures, explicit **VGGNet-CNN all-positive collapse alert** (`Accuracy = 0.4991`, `Recall = 1.0000`), and per-notebook configuration mismatch table (`Top genes`, `Max cells`, `Seed`).
- **Explainability**: Subunit-level expression and `% expressing` bar chart with a dashed 10% detection threshold line illustrating the minimum-subunit complex rule, with zero ANN/CNN biological attribution.
- **Reports**: Saved summary/configuration, database provenance, CSV downloads, interactive HTML exports, static biological figures from `docs/figures/`, and deduplicated historical CNN plots.

## Static Figures (`docs/figures/`)

[dashboard/generate_figures.py](../dashboard/generate_figures.py) generates six static 300-DPI PNG figures from saved Stage 7 outputs into `docs/figures/`: `pipeline_coverage.png`, `sender_receiver_heatmap.png`, `cell_type_hubs.png`, `compartment_crosstalk.png`, `ligand_receptor_dotplot.png`, and `top_ligand_receptor_pairs.png`.

## Validation

[dashboard/tests/test_dashboard.py](../dashboard/tests/test_dashboard.py) tests full-run counts, verified gene-symbol and compartment metadata helpers, all visualization builders, figure generation, and all seven Streamlit page renderers via `AppTest` using real saved outputs.

## Scientific interpretation

All biological outputs are transcript-expression-based and hypothesis-generating. They do not establish protein abundance, secretion, physical binding, spatial co-localization, or clinical predictions. The pipeline is CellPhoneDB-inspired and not statistically equivalent to official CellPhoneDB v2.0.
