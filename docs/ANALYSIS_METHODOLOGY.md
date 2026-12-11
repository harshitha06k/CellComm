# Stage 4: cell-type expression and ligand–receptor scoring

## Scope and source method

This stage uses only the integrated CellPhoneDB v2.0.0 records. `annotation` is
the cell-type label; `Fetus` remains the developmental/sample grouping and the
same-Fetus/different-Fetus classifier remains a separate proxy baseline.
Neither is used as a cell type. The v2 statistical method describes shuffling
cluster labels, comparing an observed interaction statistic with its null
distribution, and uses the minimum subunit expression for complexes. See the
[CellPhoneDB results documentation](https://github.com/ventolab/CellphoneDB/blob/master/docs/RESULTS-DOCUMENTATION.md)
and [v2 statistical method implementation](https://github.com/ventolab/CellphoneDB/blob/master/cellphonedb/src/core/methods/cpdb_statistical_analysis_complex_method.py).

## Input, identifiers, and normalization

The raw expression TSV is read through the Stage 2 sparse chunk cache. A pass
over sparse chunks obtains each selected cell's library size; a subsequent pass
normalizes each chunk and retains only rows with a unique CellPhoneDB Ensembl
mapping. No dense full matrix is created and raw source files are read only when
building a missing cache. Cell barcodes are strictly aligned to metadata before
analysis. Dataset identifiers such as `SYMBOL_ENSG...` are mapped using the
Ensembl portion first; symbol aliases are used only when no Ensembl suffix is
present. Ambiguous and unmapped identifiers remain explicitly labeled and are
excluded from scoring.

For cell `c` and gene `g`, counts are scaled with the full raw library size:

`x_gc = log(1 + count_gc * target_sum / library_size_c)`

The default target sum is 10,000. Cell-type mean expression is the mean of
`x_gc`. Percent expressing is the percentage of cells with raw count greater
than zero. The default expression gate is inclusive at 10 percent. This is a
configurable abundance filter, not evidence of biological activity.

## Protein and complex expression

CellPhoneDB UniProt-to-gene mappings are resolved against dataset Ensembl IDs.
When a protein has multiple mapped gene rows, its expression is the arithmetic
mean across those rows; the corresponding percent expressing is the fraction
of protein-gene rows with a nonzero count. A single missing protein mapping
makes the partner unavailable. An unresolved multi-subunit component makes the
complex unavailable, not zero.

For a partner with components `s`, the complex expression in cell type `t` is
`min_s(mean_expression[s,t])`; its expressing percentage is the minimum of
component expressing percentages. Every required subunit must be mapped, and
each must meet the configured expressing-cell gate. This follows the v2
minimum-subunit convention in spirit. Dataset normalization, mapping, and
percentage gating differ, so this pipeline does not claim exact equivalence to
CellPhoneDB's implementation.

## Direction and interaction score

The SQLite `receptor` flags define ligand/receptor orientation. An interaction
is directionally scored only when exactly one partner is flagged as receptor;
records with ambiguous flags remain unavailable. For sender type `a` and
receiver type `b`, the reported score is:

`(ligand_complex_expression[a] + receptor_complex_expression[b]) / 2`

Both component expressions, both expressing percentages, contributing UniProt
subunits, mapped Ensembl gene IDs, and the curated interaction ID are retained
in the output. The score is an expression-based summary. It is not a
probability, physical binding measurement, proof of communication, or clinical
significance.

## Permutation procedure and differences

For each iteration, labels are randomly permuted over cells, preserving the
observed annotation counts while leaving expression fixed. Protein and complex
summaries are recalculated, and the same arithmetic-mean interaction statistic
is computed for each observed, expression-qualified directed pair. The
one-sided empirical p-value is `(1 + count(null >= observed)) / (B + 1)`.
Benjamini–Hochberg correction is applied over all tested interaction × sender ×
receiver rows in the run. Rows failing the observed 10% gate or lacking required
mapping are retained with null p-values and an explanatory status.

This remains CellPhoneDB-inspired and is not statistically equivalent to official v2. The project uses CPM-like log1p normalized data and an inclusive observed expression gate (`>=10%` for both partners). The interaction score is the arithmetic mean of ligand and receptor complex means. Permutation scores use that same arithmetic mean even if one partner has zero mean expression. The empirical p-value is `(1 + count(null >= observed)) / (B + 1)`: ties count as exceedances, and the plus-one correction prevents zero p-values. BH correction is applied across threshold-passing tested interaction-by-sender-by-receiver rows. Below-threshold and unavailable rows have null p-values. These choices differ from official v2.

Cell-level exchangeable labels do not model fetus-level dependence. Results can therefore be anti-conservative when cells from the same fetus are correlated. A future sample-level analysis should permute/group by independent biological samples; the existing same/different-Fetus task remains only a proxy baseline.

## Bounded-memory execution and recovery

The command-line runner uses `run_interaction_analysis_bounded`; the original
`run_interaction_analysis` remains available as the in-memory reference. The
bounded runner writes result rows to a temporary SQLite table in batches,
updates tested-row empirical and BH-adjusted values there, then exports
`interaction_scores.csv` in batches. The result table is never assembled as a
single in-memory DataFrame. The significant-results CSV is also exported in
batches. Scores are serialized with the same pandas CSV format and numerical
precision as the reference implementation; the synthetic equivalence test
compares the complete output CSV byte-for-byte and checks each permutation's
null statistic vector.

The protein-to-gene sparse mapping and protein expression/presence matrices
are built once and reused across permutations. Each permutation recomputes
cell-type aggregates for its shuffled labels; each distinct complex is
calculated once per permutation. Temporary permutation score vectors are
released after updating exceedance counts. The in-memory BH arrays and tested
row index arrays remain proportional to the number of p-value-tested pairs,
not the full result grid.

At each configured interval (default 10 completed permutations), the runner
atomically saves a checkpoint containing the seed, RNG state, completed count,
analysis settings, CellPhoneDB v2.0.0 database SHA-256, prepared sparse input
identity, staged row count, and output progress. Restart validates these fields
and the SQLite staging database before continuing. An output CSV partial file
is truncated to its last committed byte offset on restart, preventing duplicate
rows. A valid completed sparse cache is reusable. Interrupted permutation work
since the last checkpoint interval is repeated from the saved RNG state; it is
not double-counted. The current run does not checkpoint raw-cache construction
or initial SQLite result-row staging. Those interrupted phases require a fresh
output directory. The CLI refuses to overwrite a nonempty output without a
compatible checkpoint. On successful completion, temporary SQLite and null
count snapshot files are removed; the compact completed checkpoint remains.

The default `--result-batch-size 10000` controls staging/export batch memory,
and `--checkpoint-interval 10` controls checkpoint frequency. Lower intervals
reduce recomputation after interruption at the cost of more disk writes.

## Outputs and interpretation

`interaction_scores.csv` contains directed cell-type pairs, ligand/receptor
values, percentages, subunit and gene provenance, scores, empirical p-values,
adjusted p-values, and statuses. `interaction_coverage.csv` reports mapping,
subunit, direction, and expression-gate coverage per database record.
`analysis_summary.json` summarizes run settings and coverage. Coverage counts
are tied to the exact selected cells and mapping set; significant counts depend
on the chosen permutation count and seed. Do not interpret expression as
physical communication or clinical relevance.

## Commands

Development run (small deterministic cell subset and few permutations):

```powershell
python -m src.ligand_receptor.run_analysis --max-cells 200 --permutations 5 --seed 42 --output results/stage4_smoke
```

Full intended run (only after resource and method approval):

```powershell
python -m src.ligand_receptor.run_analysis --permutations 1000 --seed 42 --output results/stage7_full_v2_1000perm --result-batch-size 10000 --checkpoint-interval 10 --profile
```

After an interruption, rerun the same command with the same settings and output path to resume from a compatible checkpoint. Do not change the seed, database, prepared input, analysis options, or checkpoint files. The runner rejects a mismatch. The full run is not automatically resumed from an incomplete raw-cache build or initial result staging; those phases require a fresh output directory.

Override `--expression`, `--metadata`, `--database`, `--cache`,
`--threshold-percent`, `--chunk-rows`, and `--target-sum` for local paths or
settings. Output directories must be new or contain the compatible checkpoint
for a resume. The default full-data mode does not cap cells; the current stage
intentionally does not run the full analysis.

Override `--expression`, `--metadata`, `--database`, `--cache`,
`--threshold-percent`, `--chunk-rows`, and `--target-sum` for local paths or
settings. Output directories must be new or empty. The default full-data mode
does not cap cells; the current stage intentionally does not run it.

## Development subset and profiling

For a bounded development run, cap cells, mapped genes, interaction records,
and permutations. The gene and interaction limits select the first records in
stable database order and are marked `development_only_subset` in the results;
they must not be used to report biological coverage or findings:

```powershell
python -m src.ligand_receptor.run_analysis --max-cells 200 --max-genes 200 --max-interactions 100 --permutations 5 --seed 42 --output results/stage4_dev --profile
```

`--max-cells` is applied before count values are parsed. If a matching complete
Stage 2 sparse cache exists, it is reused. Otherwise, the loader streams the
TSV once with pandas `usecols` for the selected cells, while still summing all
genes for full-library normalization. TSV has no row index, so the bytes must
still be traversed sequentially; only selected columns are converted to numeric
arrays. The selected sparse matrix is cached separately under the configured
cache directory using a source signature and deterministic cell selection.
This avoids rebuilding the full-cell cache for repeated smoke runs. A missing
or incomplete full cache is not treated as valid.

Use `--profile` to print elapsed times for database/header loading, metadata
alignment, cache loading/building, gene selection, expression aggregation,
observed interaction scoring, permutations, and result writing. The smoke
subset is a runtime check, not a claim that the full dataset has been processed.
The sparse protein-to-gene and detection matrices are constructed once and
reused across permutations; each iteration regroups fixed expression values by
the shuffled annotation labels.

The CLI confines cache paths to `Data/processed/expression_sparse/` and output
paths to `results/`, both under the DNN project root on C:. Before cache
creation it checks free disk space. The estimate is at least 64 MiB for a cell
subset and uses selected-cell fraction, source size, and a safety multiplier;
the full-cell cache reserves at least 512 MiB and 50% of source size. An
incomplete cache (missing manifest, missing chunks, invalid shape, or
signature mismatch) is never loaded. Recognized stale `counts_*.npz` and
selected-cache files are moved into a timestamped `incomplete_*` directory
under the same cache root, preserving them for inspection rather than deleting
them. A complete cache remains in place and is reused.
