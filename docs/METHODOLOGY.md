# Preprocessing methodology (Stage 2)

## Scope and task separation

This module prepares and validates the CellPhoneDB Maternal-Fetal Interface expression matrix. It does not infer ligand–receptor communication and does not start ANN/CNN training. The original experiment is preserved as a **same-Fetus versus different-Fetus pair-classification baseline**: its labels come from whether two cells share the `Fetus` field. This target is a developmental/sample-group proxy, not communication ground truth. Original notebooks and result files remain unchanged.

`annotation` is the cell-type field for biological cell-type work. `Fetus` and `location` are kept as separate sample/developmental and tissue-compartment fields; `final_cluster` is preserved as its own categorical/cluster field. No metadata column is substituted for another.

## Inputs and alignment

Configuration is in `configs/preprocessing.toml`, with paths relative to the project root. Metadata is loaded with the first column as cell-barcode index and is checked for the four required fields, unique/nonempty barcodes, and missing values. The expression reader reads the header separately and validates its cell-barcode set against metadata before expression processing. Different column order is accepted only with an explicit position mapping; strict mode rejects missing or extra cell IDs. Matrix input is interpreted as genes by cells, matching the supplied TSV.

The expression header has 64,734 cell columns, and metadata has 64,734 unique cell IDs. This audit-time validation is read-only and does not parse the full count body. A subsequent full cache conversion should record the exact validation report and fail closed on mismatches.

## Memory and storage strategy

The raw matrix is a 4.13 GB tab-separated text file. `iter_expression_chunks` parses configurable blocks of gene rows (default 128), validates finite nonnegative values, and converts each block to SciPy CSR. `write_sparse_cache` can stream the raw matrix once into compressed sparse row chunks and a small manifest. It is opt-in; no cache conversion over the complete dataset was run in Stage 2. `iter_sparse_cache`, `sparse_gene_statistics`, and `sparse_selected_expression` operate chunk-by-chunk so the full sparse matrix need not be resident in RAM. Only requested selected genes/cells are materialized, and only that reduced matrix becomes dense for model-ready cell features.

For 64,734 cells and 128 genes per chunk, the dense float32 values alone require about 31.6 MiB per chunk (`128 × 64,734 × 4`). Pandas parsing buffers, numeric conversion, and CSR construction add overhead; a practical peak estimate is roughly 100–250 MiB, depending on pandas/Python versions and count density. This is an estimate, not a measured full-file peak. The sparse cache size cannot be estimated without scanning the matrix because it depends on nonzero density and compression. A full conversion reads about 4.13 GB once; no full-dataset runtime was measured, so this document does not claim a processing-time estimate. The source count matrix is not copied into the sparse cache automatically and remains untouched.

## Normalization and feature fitting

`normalize_counts_cpm_log1p` performs per-cell library-size normalization to a configurable target sum (default 10,000), followed by `log1p`. Zero-library cells remain zero. The method works on dense arrays and SciPy sparse matrices and rejects negative/non-finite values.

The train/test split must be created **before** fitting any data-derived transform. `TrainFittedGeneTransform.fit` selects up to `top_genes` by variance computed on training cells only; ties are stable in input gene order. When configured, gene-wise mean and standard deviation are also fitted on training cells only. Constant genes receive scale 1 to avoid division by zero. Validation/test cells call `transform` and cannot change selected genes or fitted parameters. Per-cell CPM/log normalization uses only that cell's library total, so it does not estimate parameters across partitions.

This transformer is intended to be fitted on normalized training cells, before pair construction. If pair-level scaling is needed later, that scaler must likewise be fitted only on training pairs. A transformed matrix should preserve a documented gene-name list from `get_feature_names`.

## Split strategies and default

`split_cells` returns row positions and is designed to run before pair construction, preventing one underlying cell from appearing in multiple partitions.

- **Cell-level stratified split (`strategy="cell"`)** keeps each cell exclusive to one partition and attempts to retain annotation-label proportions. However, all partitions can contain cells from the same `Fetus` and `location`; this estimates held-out-cell performance within represented groups and can overstate performance on a new sample or developmental group.
- **Group-level split (`strategy="group"`)** keeps every selected group in only one partition. The configured default groups on `Fetus`, the available sample/developmental field, reducing cross-partition group leakage. This is more conservative for generalization beyond observed groups, but there are only seven Fetus values, no donor identifier, and no guarantee every annotation occurs in each partition. Metrics can be unstable and the held-out group may represent an unseen developmental stage. It is not a substitute for independent donor replication.

The default is therefore a group split on `Fetus` when estimating generalization outside the observed grouping. The split output and class/group coverage must be inspected before modeling. The cell-level strategy remains available for within-group exploratory performance. Neither split strategy validates cell communication.

## Cell-type summaries

`get_cell_labels` defaults to `annotation` and allows explicit access to `Fetus`, `location`, or `final_cluster`. `summarize_expression_by_annotation` expects a cell-by-gene matrix in metadata row order and reports each gene's mean and fraction of cells with expression greater than zero per annotation. This helper currently expects the selected matrix to fit in memory; use it on a selected-gene/cell subset rather than the full dense raw matrix.

## Validation and reproducibility

Tests use a tiny four-cell, three-gene fixture, avoiding the raw dataset. They check required metadata fields, barcode membership and order, chunk parsing, sparse statistics, dense/sparse normalization parity, training-only feature fitting, and cell/group partition disjointness. Random splits accept an explicit seed, defaulting to 42 through configuration. No raw-dataset conversion, model training, or full-dataset benchmark was run.

The historical ANN/CNN notebooks, metric JSONs, and comparison artifacts are preserved under `CNN_ANN/` and `results/original_cnn_results/`, while the raw 4.13 GB expression TSV remains solely at `Data/raw_data_10x.txt` (never duplicated) alongside `Data/meta_10x.txt`. Refer to [FINAL_PROJECT_STRUCTURE.md](FINAL_PROJECT_STRUCTURE.md) and [CLEANUP_REPORT.md](CLEANUP_REPORT.md) for the current inventory and SHA-256 verification records.
