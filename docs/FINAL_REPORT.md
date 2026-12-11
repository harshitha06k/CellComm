# CellComm-AI: Transcript-Expression-Based Ligand–Receptor Analysis at the Human Maternal–Fetal Interface

**Final Technical Report**  
**Project Root:** `the project root`  
**Primary Biological Output:** `results/stage7_full_v2_1000perm/` (64,734 cells, CellPhoneDB v2.0.0, 1,000 permutations, seed 42)

---

## 1. Abstract

CellComm-AI investigates cell–cell signaling potential across the human maternal–fetal interface using single-cell RNA sequencing (64,734 cells across 32 annotated cell types and 31,764 gene rows) paired with the curated **CellPhoneDB v2.0.0** ligand–receptor database (1,396 interactions, 112 multi-subunit complexes). Early exploratory notebooks in this repository trained six 1D-CNN/ANN architectures on a synthetic same-`Fetus` versus different-`Fetus` cell-pair classification proxy. Rather than misrepresenting that proxy classifier as biological interaction prediction, the completed project isolates the historical deep-learning artifacts and builds a reproducible, memory-bounded, CellPhoneDB v2.0.0-inspired statistical pipeline. Across all 64,734 strictly aligned cells and 1,000 label permutations (seed 42), 1,000 curated interactions were mapped and direction-resolvable, 475 passed the 10% cell-type expression threshold in at least one directed cell-type pair, and **28,143 directed interaction × sender × receiver rows** (representing **475 unique ligand–receptor pairs**) reached significance at Benjamini–Hochberg FDR < 0.05. All findings are packaged in a read-only, seven-page Streamlit dashboard and static publication-style figures. Because expression-based scores reflect mRNA abundance rather than protein secretion, receptor binding, or spatial proximity, all reported interactions are strictly hypothesis-generating.

---

## 2. Biological Background and Motivation

Pregnancy success depends on coordinated signaling between fetal trophoblast/placental populations (`VCT`, `SCT`, `EVT`, Hofbauer cells `HB`, fetal fibroblasts `fFB1`/`fFB2`, fetal endothelial cells `Endo (f)`) and maternal decidual stromal, endothelial, and immune cells (`dS1`–`dS3`, `dNK1`–`dNK3`, `dNK p`, `dM1`–`dM3`, `DC1`/`DC2`, `Tcells`, `Endo (m)`). Single-cell transcriptomics allows systematic hypothesis generation about which cell populations co-express complementary ligands and receptors—including heteromeric receptor or ligand complexes where every subunit must be present for functional assembly.

---

## 3. Research Problem

Two core problems needed to be solved simultaneously:

1. **Scientific integrity & task separation**: A Stage 1 audit ([PROJECT_AUDIT.md](PROJECT_AUDIT.md)) revealed that the six original ANN/CNN notebooks selected `Fetus` (`D6`–`D12`) rather than `annotation` as the classification label, suffered from pre-split scaling and cell reuse across train/validation/test splits, and had no ligand–receptor database integration. Resolving the biological question required building a genuine curated ligand–receptor statistical pipeline while transparently preserving—never conflating—the historical ANN/CNN experiments.
2. **Computational scalability on commodity hardware**: The raw expression matrix (`Data/raw_data_10x.txt`) is a **4.13 GB** dense tab-separated file (31,764 genes × 64,734 cells), and expanding 1,396 interactions across 32 × 32 = 1,024 directed cell-type pairs yields **1,429,504 output rows** evaluated across 1,000 permutations on a 16 GB RAM Windows workstation.

---

## 4. Dataset Description

- **Expression Matrix (`Data/raw_data_10x.txt`)**: 4,126,746,157 bytes; 31,764 unique gene row identifiers (`SYMBOL_ENSG...` format) × 64,734 cell columns.
- **Metadata (`Data/meta_10x.txt`)**: 3,011,006 bytes; 64,734 unique cell barcodes with four fields:
  - `annotation`: **32 biological cell types** (ranging from 98 cells in `Endo (f)` to 9,342 cells in `VCT`; zero missing values).
  - `location`: **3 tissue compartments** across aligned cells: `Decidua` (**36,186 cells**, 55.9%), `Placenta` (**18,547 cells**, 28.7%), and `Blood` (**10,001 cells**, 15.4%).
  - `Fetus`: **7 developmental/sample labels** (`D6`–`D12`).
  - `final_cluster`: **38 integer cluster identifiers**.
- **Strict Barcode Alignment**: Confirmed 64,734 / 64,734 exact cell-barcode match between expression columns and metadata index (`strict_barcode_alignment: true`).

---

## 5. CellPhoneDB v2.0.0 Database Integration

The biological database (`Data/database/cellphonedb_v2/`) is pinned to the official [`ventolab/cellphonedb-data`](https://github.com/ventolab/cellphonedb-data) release **tag `v2.0.0`** (commit `05d95adc6ebb3546f302c8ec422d1b86594cd8df`, `cellphone.db` SHA-256 `0aa51e571d75a9beb08be0cfa6c46e205730879f02a0921377c9cc29b617dc16`) and verified on every load via [database_loader.py](../src/ligand_receptor/database_loader.py) and `provenance.json` ([DATABASE_INTEGRATION.md](DATABASE_INTEGRATION.md)):

- **1,396** curated interactions (`interaction_input.csv` / SQLite `interaction_table`).
- **1,252** gene mapping rows (`gene_input.csv`) spanning **1,251** unique human Ensembl stable IDs (note: `IGF2` has one blank `hgnc_symbol` row `ENSG00000284779` that retains valid `gene_name` and Ensembl/UniProt keys).
- **978** protein records (`protein_input.csv`).
- **112** multi-subunit complexes (`complex_input.csv`: **106 dimers** + **6 trimers** = **230** UniProt subunit slots; 232 rows after expanding two UniProt accessions that map to two Ensembl IDs each: `P61769`/B2M and `P38484`/IFNGR2).
- **Dataset gene coverage**: **955 of 1,251** (76.34%) CellPhoneDB v2 Ensembl IDs match unambiguously to rows in `Data/raw_data_10x.txt`.

> [!NOTE]
> Redistribution terms for upstream curated records in `cellphonedb-data` v2.0.0 are not explicitly licensed in the data tag (distinct from the MIT software license); therefore `provenance.json` marks database redistribution as unverified for external publishing.

---

## 6. Overall Project Architecture

```mermaid
flowchart LR
    subgraph B1["BRANCH 1: Historical Proxy Baseline (Preserved, Separate)"]
        N["CNN_ANN/cnn_models/*.ipynb<br/>6 PyTorch Notebooks"] -->|"Label = Fetus (D6-D12)<br/>Same vs. Different Fetus"| M["results/original_cnn_results/<br/>LeNet, AlexNet, VGGNet,<br/>ZFNet, GoogLeNet, ResNet"]
        M --> CMP["CNN_ANN/comparision.ipynb<br/>18 Historical Plots"]
    end

    subgraph B2["BRANCH 2: CellPhoneDB v2.0.0 Biological Pipeline"]
        RAW["Data/raw_data_10x.txt (4.13 GB)<br/>+ Data/meta_10x.txt (64,734 cells)"] --> SP["src/preprocessing/<br/>249 Sparse CSR Chunks<br/>CPM 10,000 + log1p"]
        DB["Data/database/cellphonedb_v2/<br/>1,396 Interactions, 112 Complexes"] --> LR["src/ligand_receptor/<br/>955 Mapped Genes<br/>Min-Subunit + Direction Flags"]
        SP --> LR
        LR --> PERM["bounded_analysis.py<br/>1,000 Permutations (Seed 42)<br/>BH-FDR + SQLite Checkpointing"]
        PERM --> RES["results/stage7_full_v2_1000perm/<br/>1,429,504 Directed Rows<br/>28,143 Significant (q < 0.05)"]
    end

    CMP --> DASH["dashboard/app.py<br/>7-Page Read-Only Streamlit UI<br/>+ docs/figures/ Static Plots"]
    RES --> DASH
```

Branch 1 and Branch 2 are strictly decoupled: no ANN or CNN prediction feeds into biological scoring, and the `Explainability` page inspects only transcript-expression components.

---

## 7. Preprocessing Methodology

Implemented in [src/preprocessing/](../src/preprocessing) and documented in [METHODOLOGY.md](METHODOLOGY.md):

1. **Chunked sparse ingestion**: `iter_expression_chunks` reads 128 gene rows at a time, validates finite non-negative counts, and writes compressed SciPy CSR chunks (`Data/processed/expression_sparse/counts_00000.npz` through `counts_00248.npz` + `manifest.json`, totaling 31,764 rows × 64,734 cells and 154,719,425 nonzeros).
2. **Per-cell normalization**: Each cell's counts are scaled against its **full raw library size** across all 31,764 genes to a target sum of `10,000.0`, followed by `log1p` (`x_gc = log(1 + count_gc * 10000 / library_size_c)`). Zero-library cells remain zero.
3. **Database-targeted subsetting**: Only the 955 rows mapping unambiguously to CellPhoneDB v2 Ensembl IDs are retained in the sparse matrix (`955 × 64,734`) for permutation scoring.

---

## 8. Cell-Level and Metadata Handling

- `annotation` is used exclusively as the biological cell-type label (32 labels).
- `Fetus` (`D6`–`D12`) and `location` (`Decidua`, `Placenta`, `Blood`) are preserved as separate metadata dimensions ([cell_annotation.py](../src/preprocessing/cell_annotation.py)).
- For split-based ML workflows, `split_cells` defaults to group-level splitting on `Fetus` (`configs/preprocessing.toml`), while `TrainFittedGeneTransform` fits variance selection and scaling on training cells only to eliminate leakage.
- For downstream compartment visualization, each `annotation` cell type is mapped to its **modal `location`** across the 64,734 aligned barcodes while transparently noting that 28 of 32 annotations also contain minor counts in secondary compartments.

---

## 9. Ligand–Receptor Expression Analysis

Implemented in [interaction_scoring.py](../src/ligand_receptor/interaction_scoring.py) and [expression_analysis.py](../src/ligand_receptor/expression_analysis.py):

1. **Gene-to-protein aggregation**: Ensembl gene IDs map to UniProt proteins; multiple Ensembl rows for one UniProt are averaged for expression and detection.
2. **Direction resolution**: SQLite `multidata_table` `receptor` flags orient ligand → receptor direction. Interactions are eligible for directional scoring only when **exactly one** partner is flagged as receptor (`1,000` eligible mapped interactions; `358` mapped interactions have ambiguous receptor flags and are preserved in output with `status = "unavailable_or_ambiguous"`).
3. **Inclusive 10% prevalence gate**: Both ligand and receptor partners must be expressed (> 0 raw count) in **at least 10%** (`>= 10.0%`) of cells in their respective sender and receiver cell types.
4. **Interaction score**: Arithmetic mean `(ligand_expression[sender] + receptor_expression[receiver]) / 2`.

---

## 10. Complex-Subunit Handling

Implemented in [complex_parser.py](../src/ligand_receptor/complex_parser.py):

- For any multi-subunit complex with subunits $s \in S$, complex mean expression in cell type $t$ is $\min_{s \in S} \text{mean}_{s, t}$, and complex expressing percentage is $\min_{s \in S} \text{pct}_{s, t}$.
- **Strict unavailability rule**: All required subunits must map to dataset Ensembl genes. Out of 112 complexes, 111 have all required subunits mapped; `Glycoprotein Ib` lacks UniProt `P13224` in the dataset, making `38` interactions `unavailable_or_ambiguous` (never coerced to zero expression).

---

## 11. Permutation Testing and BH-FDR

- **Label permutation**: Across `B = 1,000` iterations (seed `42`, `numpy.random.default_rng(42)`), `annotation` labels are shuffled across all 64,734 cells while holding expression values and cell-type counts fixed.
- **Empirical p-value**: $p = (1 + \text{count}(\text{null} \ge \text{observed})) / (B + 1)$. With $B = 1,000$, the minimum attainable empirical p-value is $1 / 1001 \approx 0.000999$.
- **Multiple testing**: Benjamini–Hochberg FDR (`alpha = 0.05`) is applied across the **40,745** observed-threshold-passing directed rows; `unavailable_or_ambiguous` and `below_expression_threshold` rows retain null p-values.
- **Methodological distinction from official CellPhoneDB v2**: As audited in [STATISTICAL_AUDIT.md](STATISTICAL_AUDIT.md), this pipeline is **CellPhoneDB-inspired**, differing in: (a) log1p-CPM normalized input vs. raw/unlogged counts, (b) inclusive `>= 10%` vs. strict `> 10%` threshold, (c) arithmetic-mean null scores even when one partner is zero vs. `(x > 0)*(y > 0)*(x+y)/2`, (d) `+1` empirical p-value with `>=` tie counting vs. strict `>` over `B`, and (e) added BH-FDR correction.

---

## 12. Memory-Bounded Implementation and Checkpointing

Implemented in [bounded_analysis.py](../src/ligand_receptor/bounded_analysis.py) and [run_analysis.py](../src/ligand_receptor/run_analysis.py):

- Precomputes sparse protein-expression and detection matrices once and memoizes each unique complex once per permutation.
- Streams all **1,429,504** output rows to a temporary SQLite staging table in 10,000-row batches, updates empirical/adjusted p-values in place, and exports `interaction_scores.csv` (**272,006,689 bytes**) and `significant_interactions.csv` (**6,901,505 bytes**) in batches before removing the temporary SQLite file.
- Atomically saves `analysis_checkpoint.json` every 10 permutations (seed, PCG64 RNG state, database SHA-256, prepared-input SHA-256, and byte offset) for crash-safe resumption without duplicate rows.
- Measured runtime: **945.850 s** (~15.8 min) for initial sparse-cache construction plus **62.662 s** for bounded permutation scoring and CSV export ([FULL_ANALYSIS_RESULTS.md](FULL_ANALYSIS_RESULTS.md)).

---

## 13. Full Analysis Results (`results/stage7_full_v2_1000perm/`)

| Stage / Metric | Unit | Measured Value |
|---|---|---:|
| Cells processed & strictly aligned | Cells | 64,734 |
| Input gene rows / mapped CellPhoneDB v2 Ensembl IDs | Genes | 31,764 / 955 |
| Cell types (`annotation`) / directed cell-type pairs | Labels / Pairs | 32 / 1,024 |
| Curated CellPhoneDB v2.0.0 interactions | Interaction IDs | 1,396 |
| Both partners mapped & all subunits available | Interaction IDs | 1,358 |
| Mapped & direction-resolvable (eligible for scoring) | Interaction IDs | 1,000 |
| Interactions passing >=10% gate in >=1 pair | Interaction IDs | 475 |
| Full directed score grid | Directed rows | 1,429,504 |
| Tested directed rows (>=10% gate passed) | Directed rows | 40,745 |
| Significant directed rows (BH-FDR < 0.05) | Directed rows | 28,143 |
| Rows at 1,000-permutation floor (BH-FDR < 0.01; `q = 0.001632`) | Directed rows | 26,732 |
| Unique ligand–receptor pairs among significant rows | Unique LR pairs | 475 |

**Leading Cell-Type Hubs (count of significant directed rows at BH-FDR < 0.05):**
- **Top Senders**: `dM3` (1,351), `dM1` (1,287), `fFB2` (1,163), `dM2` (1,104), `dNK p` (1,096).
- **Top Receivers**: `dM3` (1,523), `Endo (f)` (1,258), `VCT` (1,242), `fFB1` (1,205), `HB` (1,202).

**Leading Ligand–Receptor Axes (verified via `gene_input.csv`):**
- **Broadest prevalence**: `FAM3C (Q92520) -> HLA-C (HLAC)` (548 directed pairs), `COPA (P53621) -> CD74 (P04233)` (524), `MIF (P14174) -> CD74 (P04233)` (514), `LGALS9 (O00182) -> CD47 (Q08722)` (496), `GRN (P28799) -> TNFRSF1A (P19438)` (475).
- **Highest expression score**: `MIF (P14174) -> CD74 (P04233)` (score `4.345`, `Epi1 -> DC1`), `SPP1 (P10451) -> CD44 (P16070)` (score `3.943`, `HB -> dM1`), `APP (P05067) -> CD74 (P04233)` (score `3.936`, `Endo (m) -> DC1`).
- **Maternal–fetal immune-tolerance axes**: `HLA-E (P13747) -> KLRC1 (P26715)` (252 pairs, peak `2.842`) and `HLA-E (P13747) -> CD94:NKG2A` complex (250 pairs, peak `2.493`), alongside `IL27 -> IL27 receptor` and `IL1B (P01584) -> IL1 receptor inhibitor` (`dM1 -> EVT`, score `1.286`).

---

## 14. Biological Visualizations (`docs/figures/`)

Six static figures generated directly from `results/stage7_full_v2_1000perm/` and `Data/meta_10x.txt` via [dashboard/generate_figures.py](../dashboard/generate_figures.py):

1. [pipeline_coverage.png](figures/pipeline_coverage.png) — Separates interaction-level counts (1,396 → 1,358 → 1,000 → 475) from directed pair-row counts (1,429,504 → 40,745 → 28,143 → 26,732) by unit.
2. [sender_receiver_heatmap.png](figures/sender_receiver_heatmap.png) — 32 × 32 heatmap of significant directed interaction counts (`q < 0.05`), avoiding permutation-floor saturation.
3. [cell_type_hubs.png](figures/cell_type_hubs.png) — Top 15 outgoing sender and incoming receiver cell types colored by modal tissue compartment.
4. [compartment_crosstalk.png](figures/compartment_crosstalk.png) — Cell counts across `Decidua`, `Placenta`, and `Blood` alongside modal-compartment significant interaction counts and mean scores.
5. [ligand_receptor_dotplot.png](figures/ligand_receptor_dotplot.png) — CellPhoneDB-style dot plot of the top 20 active ligand–receptor pairs across leading cell-type pairs with permutation-floor legend.
6. [top_ligand_receptor_pairs.png](figures/top_ligand_receptor_pairs.png) — Side-by-side comparison of top 15 axes by breadth (significant pair count) vs. peak expression score.

---

## 15. Historical ANN/CNN Experiments

Preserved under `CNN_ANN/` and `results/original_cnn_results/` (12 metric rows, 18 deduplicated plots):

| Architecture | ANN Acc / F1 | CNN Acc / F1 | Top Genes | Max Cells | Seed | Key Audit Finding |
|---|---:|---:|---:|---:|---:|---|
| LeNet | 0.7239 / 0.7337 | 0.7178 / 0.7444 | 150 | 2,000 | 123 | Same/different `Fetus` proxy task |
| AlexNet | 0.6873 / 0.6678 | 0.6651 / 0.6667 | 300 | 25,000 | 7 | Largest subsample |
| **VGGNet** | 0.6887 / 0.7021 | **0.4991** / 0.6659 | 250 | 2,800 | 256 | **CNN collapsed to all-positive (`TN=0, FP=280, FN=0, TP=279`, Recall `1.0000`)** |
| ZFNet | 0.7373 / 0.7475 | 0.7408 / 0.7582 | 200 | 3,000 | 42 | Highest proxy F1 under non-controlled setup |
| GoogLeNet | 0.6208 / 0.6161 | 0.6329 / 0.6681 | 100 | 1,500 | 99 | `N_PER_PAIR=150` overridden to 300 in code |
| ResNet | 0.6932 / 0.6972 | 0.6799 / 0.7300 | 175 | 1,800 | 13 | Residual 1D CNN |

Because each notebook used different cell limits, gene counts, seeds, pre-split `StandardScaler`, and pair-level random splits (allowing shared cells across train/test), these scores cannot be compared as a controlled architecture benchmark and do not measure biological communication.

---

## 16. Dashboard Architecture

The read-only Streamlit application ([dashboard/app.py](../dashboard/app.py), [dashboard/data_access.py](../dashboard/data_access.py)) provides seven pages over saved outputs:

1. **Overview**: Dataset metrics, unit-aware coverage chart, `Decidua`/`Placenta`/`Blood` breakdown, and top active ligand–receptor table with verified gene symbols.
2. **Cell Explorer**: Compartment-stacked cell counts, 955 CellPhoneDB-mapped gene filter, per-cell-type mean/% bars, and top-20 active mapped-gene heatmap.
3. **Ligand–Receptor Explorer**: Gene-symbol-enriched selectors, quick `q < 0.05` filter, complex subunit display, explicit `unavailable_or_ambiguous` / `below_expression_threshold` explanations, and bounded CSV download (≤ 100,000 rows).
4. **Communication Network**: Top-N weighted directed network, separate autocrine self-loop summary, 32 × 32 heatmap (`Count`, `Mean score`, `-log10(min q)`), compartment matrix, and CellPhoneDB-style dot plot.
5. **Model Comparison**: Separate historical metrics, VGGNet collapse callout, and per-notebook configuration table.
6. **Explainability**: Subunit-level expression and `% expressing` bar chart with 10% gate line illustrating the minimum-subunit rule (zero ANN/CNN attribution).
7. **Reports**: CSV/JSON/HTML exports, static figures from `docs/figures/`, provenance manifests, and historical CNN gallery.

---

## 17. Validation and Testing

- Automated suite (`tests/` + `dashboard/tests/`): covers metadata alignment, sparse chunk normalization, `TrainFittedGeneTransform` anti-leakage, CellPhoneDB v2.0.0 schema/checksum/complex parsing, synthetic equivalence and checkpoint recovery for `run_interaction_analysis_bounded`, path/disk guards, gene-symbol/compartment mapping integrity, figure generation, and Streamlit `AppTest` rendering across all 7 pages.
- Full-output integrity checks confirmed zero NaN/Inf in populated statistics, zero duplicate interaction/sender/receiver keys, and exact CSV reproduction between `interaction_scores.csv` (`adjusted_p_value < 0.05`) and `significant_interactions.csv`.

---

## 18. Limitations

1. **Hypothesis-generating transcriptomics only**: mRNA expression does not prove protein translation, ligand secretion, receptor dimerization, spatial co-localization, or signaling flux.
2. **Cell-level permutation assumption**: Shuffling `annotation` globally across 64,734 cells treats cells from the same fetus (`D6`–`D12`) as independent, which can yield anti-conservative p-values.
3. **1,000-permutation resolution floor**: `26,732` of `28,143` significant rows tie at $p = 1/1001$ ($q = 0.001632$), preventing p-value ranking among top floor-tied interactions.
4. **Database & mapping gaps**: 296 of 1,251 v2 Ensembl IDs are absent from the dataset (`38` incomplete interactions, including `Glycoprotein Ib`), `358` mapped interactions have ambiguous receptor flags, and database version is v2.0.0 rather than v5.0.0.
5. **Historical ANN/CNN limitations**: Proxy `Fetus` labels, pre-split scaling/cell leakage, mismatched configs, and VGGNet-CNN collapse.

---

## 19. Future Improvements

1. **Fetus-stratified / donor-blocked permutation testing** or mixed-effects validation across independent donors to remove intra-sample correlation bias.
2. **Higher permutation resolution (e.g., 10,000 permutations)** or adaptive permutation refinement for top floor-tied interactions.
3. **Spatial transcriptomics / Visium integration** to test whether predicted maternal–fetal partners co-localize anatomically in decidual vs. villous regions.
4. **Controlled leakage-free DL baseline** using the existing `TrainFittedGeneTransform` and `Fetus`-grouped `split_cells` pipeline if supervised cell/state modeling is revisited.
5. **CellPhoneDB v5.0.0 evaluation** under a separate versioned directory after verifying database licensing.

---

## 20. References and Data Provenance

1. Vento-Tormo R, Efremova M, Botting RA, et al. *Single-cell reconstruction of the early maternal–fetal interface in humans*. **Nature** 563, 347–353 (2018).
2. Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. *CellPhoneDB: inferring cell–cell communication from combined expression of multi-subunit receptor–ligand complexes*. **Nature Protocols** 15, 1484–1506 (2020). doi:`10.1038/s41596-020-0292-x`.
3. Official CellPhoneDB data repository (`ventolab/cellphonedb-data`, tag `v2.0.0`, commit `05d95adc6ebb3546f302c8ec422d1b86594cd8df`): local provenance recorded in [Data/database/cellphonedb_v2/provenance.json](../Data/database/cellphonedb_v2/provenance.json).
4. Project audits and methodology: [STATISTICAL_AUDIT.md](STATISTICAL_AUDIT.md), [DATABASE_INTEGRATION.md](DATABASE_INTEGRATION.md), [ANALYSIS_METHODOLOGY.md](ANALYSIS_METHODOLOGY.md), [FULL_ANALYSIS_RESULTS.md](FULL_ANALYSIS_RESULTS.md), [CLEANUP_REPORT.md](CLEANUP_REPORT.md).
