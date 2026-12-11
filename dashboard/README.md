# CellComm-AI Research Dashboard

Read-only Streamlit dashboard for the maternal–fetal interface single-cell project. The default biological result source is the completed full run at `results/stage7_full_v2_1000perm/`. The dashboard does not rerun preprocessing, permutation analysis, model training, or database integration.

## Setup

Run from the repository root:

```powershell
python -m pip install -r dashboard/requirements.txt
streamlit run dashboard/app.py
```

The app resolves all project paths relative to its own file (`Data/`, `results/`, `configs/`, `docs/figures/`). Large repetitive text columns in the 272 MB score CSV are loaded categorically while retaining full float64 precision and caching read-only DataFrames via `st.cache_resource`. Filtered CSV exports in the Ligand–Receptor Explorer are bounded to 100,000 rows.

The public source upload excludes the raw dataset, sparse cache, CellPhoneDB database contents, and generated full-run result tables. Those files must be supplied locally for the complete biological dashboard; the app reads saved results and never launches analysis. Database versioning, attribution, and licensing notes are in [`docs/DATABASE_INTEGRATION.md`](../docs/DATABASE_INTEGRATION.md).

## Pages

- **Overview:** 64,734 cells across `Decidua` (36,186), `Placenta` (18,547), and `Blood` (10,001); 31,764 input genes (955 mapped to CellPhoneDB v2.0.0); unit-separated coverage chart; and top-15 active ligand–receptor pairs with verified gene symbols.
- **Cell Explorer:** Compartment-stacked cell counts across 32 annotations, toggle to filter the 955 CellPhoneDB-mapped genes, per-cell-type mean expression and `% expressing` bars, and a default heatmap of the top-20 active mapped genes.
- **Ligand–Receptor Explorer:** Gene-symbol-enriched partner selectors (`Symbol (UniProt)`), quick `BH-FDR < 0.05` toggle, sender/receiver/FDR/status filters, complex subunit symbols, explicit unavailable/below-threshold notes, and bounded CSV download.
- **Communication Network:** Top-N weighted directed intercellular graph, separate autocrine self-loop summary, 32 × 32 heatmap (`Significant interaction count`, `Mean expression score`, or `-log10(min q)`), modal `Decidua`/`Placenta`/`Blood` crosstalk matrix, and a CellPhoneDB-style dot plot with explicit permutation-floor caveats.
- **Model Comparison:** Historical `same-Fetus` vs. `different-Fetus` ANN/CNN results for all six architectures, VGGNet-CNN all-positive collapse alert (`Accuracy = 0.4991`, `Recall = 1.0000`), and per-notebook configuration table.
- **Explainability:** Subunit-level expression and `% expressing` bar chart against the 10% detection gate illustrating the minimum-subunit rule (no ANN/CNN attribution).
- **Reports:** CSV/JSON/HTML exports, static figures from `docs/figures/`, saved provenance manifests, and deduplicated historical CNN plots.

## Static Figures

Generate or refresh static figures in `docs/figures/` from saved outputs:

```powershell
$env:PYTHONDONTWRITEBYTECODE='1'; python dashboard/generate_figures.py
```

## Tests

From the project root:

```powershell
$env:PYTHONDONTWRITEBYTECODE='1'; python -m pytest dashboard/tests -q
```

## Scientific Interpretation

Results are CellPhoneDB v2.0.0-inspired, transcript-expression-based, and strictly hypothesis-generating. They do not establish protein abundance, physical binding, spatial proximity, or clinical predictions. With 1,000 permutations, 26,732 of 28,143 significant rows tie at the empirical p-value floor (`p = 1/1001`, `q = 0.001632`).
