# Final Project Structure Audit

> **Historical snapshot:** This inventory predates the final Priority 1 path/casing updates and 40-test suite. The seven notebook path resolvers and active path casing were subsequently corrected; see [FINAL_COMPLETION_REPORT.md](FINAL_COMPLETION_REPORT.md). Use [GITHUB_PREPARATION_REPORT.md](GITHUB_PREPARATION_REPORT.md) and its upload inventory for the current public-upload plan.

Audited from the current project root on 2026-12-11. This inventory reflects the files that exist now; older relocation plans are historical records, not the current layout.

## Directory tree

```text
.
├── CNN_ANN/
│   ├── cnn_models/                 # six original architecture notebooks and historical metric JSONs
│   ├── model_comparison/           # original comparison notebook, plots, and explanatory PDF
│   ├── Data/meta_10x.txt           # exact duplicate of project metadata; retained as historical artifact
│   ├── ORGANIZATION_MANIFEST.json  # earlier organization plan; contains stale planned paths
│   ├── results_explanation.pdf
│   └── README.md
├── configs/                        # preprocessing TOML and full-analysis JSON configuration
├── dashboard/                      # Streamlit app, path/data access, setup requirements, dashboard tests
├── Data/
│   ├── raw_data_10x.txt             # original raw expression matrix
│   ├── meta_10x.txt                 # project metadata
│   ├── database/cellphonedb_v2/     # CellPhoneDB v2.0.0 database tables and provenance
│   └── processed/expression_sparse/ # validated full sparse cache, two selected-cell caches
├── docs/                            # methods, audits, results, provenance, structure and cleanup records
├── results/
│   ├── original_cnn_results/{LeNet,AlexNet,VGGNet,ZFNet,GoogLeNet,ResNet}/
│   │                                # six architecture metric JSONs and historical plots
│   ├── biological_analysis/         # reserved folder with README; completed runs remain in place
│   ├── stage4_smoke_retry/          # 200-cell development subset outputs
│   ├── stage5b_targeted/            # targeted development validation and selection artifacts
│   └── stage7_full_v2_1000perm/     # completed full analysis, checkpoint, CSVs and preprocessing artifacts
├── src/
│   ├── ligand_receptor/             # database integration, scoring, CLI, bounded analysis
│   └── preprocessing/               # loading, validation, normalization, annotation and splits
├── tests/                           # project tests and small fixture data
├── CellPhoneDB_v20_Inferring_cell-cell_communication_.pdf
└── README.md
```

The sparse cache has 249 manifest-listed `counts_*.npz` chunks (31,764 genes × 64,734 cells), plus `manifest.json` and two smaller subset caches. The full cache is valid and retained. The dashboard reads saved full-run outputs and metadata and does not depend on this cache for result viewing.

## Purpose and scientific separation

`CNN_ANN/` and `results/original_cnn_results/` contain the six historical CNN experiments and their comparison artifacts. Their task is same-Fetus/different-Fetus proxy classification. They are not ligand–receptor communication models.

`src/ligand_receptor/`, `Data/database/cellphonedb_v2/`, and `results/stage7_full_v2_1000perm/` comprise the separate CellPhoneDB v2.0.0-inspired transcript-expression analysis. The full run records 1,000 permutations with seed 42 and 1,429,504 directed rows. These results are transcript-expression-based and hypothesis-generating; they do not establish physical communication or clinical prediction.

## Current path and reference audit

- The dashboard's full-run path resolves to `results/stage7_full_v2_1000perm/`; its CNN metrics loader finds the six architecture result folders. Its plot loader searches both current plot locations and de-duplicates identical images by SHA-256.
- The six CNN notebooks and comparison notebook were preserved without modification during this cleanup. They were not executed. Their input root discovery works from the project root but may select the metadata-only `CNN_ANN/Data/` when launched with `CNN_ANN/` as the working directory. Their output references also retain former `original_experiments/...` locations. These are unresolved notebook-path caveats.
- `CNN_ANN/ORGANIZATION_MANIFEST.json`, `docs/PROJECT_AUDIT.md`, `docs/PROJECT_STRUCTURE.md`, and some older methodology/planning reports describe an earlier folder arrangement. They are retained as historical records; use this document and `docs/CLEANUP_REPORT.md` for current structure and cleanup status.
- Active configurations use `Data/...` for expression and metadata. Cache/database references in some configs and commands use lowercase `data/`; Windows resolves these case-insensitively, but case-sensitive systems may not. Normalize those references before moving this project to a case-sensitive filesystem.
- The complete recursive audit encountered ten access-denied pytest scratch directories. They were not inspected or removed; see the cleanup report and manifest.

## Validation snapshot

- All six architecture notebook files and all six metric JSONs remain present. There are 12 historical ANN/CNN metric rows and 18 unique original plot files surfaced by dashboard data access.
- Full analysis artifacts remain present and readable. The checkpoint is complete for 1,000 permutations, seed 42. Stream validation found no invalid p-values or non-finite numerical values in score rows.
- 69 protected files (raw/metadata inputs, database, original CNN files and full-run artifacts) match their pre-cleanup SHA-256 values.
- Cleanup removed 137 verified disposable files (incomplete/duplicate cache files and Python bytecode), totaling 226,224,928 logical bytes. No protected experiment or biological result was deleted.
- Project test suite: 37 passed; one `PytestRemovedIn10Warning`. Pytest also emitted a Windows temporary-directory cleanup `PermissionError` after the successful test result.
- The final free-space reading was approximately 33.3 GB. Disk free space varied across audit readings, so the reliable cleanup quantity is the verified 226,224,928 logical bytes removed, rather than attributing all free-space change to cleanup.
