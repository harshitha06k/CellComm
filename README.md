# CellComm
### Maternal–Fetal Interface Cell–Cell Communication Analysis

CellComm is a memory-bounded, **CellPhoneDB v2.0.0-inspired** transcript-expression analysis project studying ligand–receptor pairs at the human maternal–fetal interface.

The project combines two separate research branches:

- A ligand–receptor analysis pipeline using single-cell expression data and curated CellPhoneDB v2.0.0 resources.
- Six historical ANN/CNN proxy experiments investigating same-Fetus versus different-Fetus cell-pair classification.

The neural network experiments are independent of the biological communication analysis and do not predict ligand–receptor interactions.

> **Scientific scope:** Expression-based scores and permutation p-values are hypothesis-generating. They do not establish protein abundance, secretion, physical binding, spatial proximity, or clinical outcomes. CellComm is an independent CellPhoneDB-inspired implementation, not the original CellPhoneDB software.

## Research Dataset

The study dataset contains:

| Characteristic | Value |
|---|---:|
| Analyzed cells | 64,734 |
| Input gene rows | 31,764 |
| Annotated cell types | 32 |
| Tissue compartments | 3 |

The metadata fields `Fetus`, `location`, `final_cluster`, and `annotation` are maintained separately. The `annotation` field is used for cell-type analysis.

The three tissue compartments are:
- Decidua
- Placenta
- Blood

The raw expression matrix and metadata are not included in this public repository. See [Dataset Setup](#dataset-setup).

## Completed Biological Analysis

The completed full-data analysis used:

- CellPhoneDB v2.0.0 curated resources.
- All 64,734 cells.
- 1,000 label permutations.
- Random seed 42.
- An inclusive 10% expression threshold.
- Benjamini–Hochberg false discovery rate correction.

### Key results

| Metric | Result |
|---|---:|
| Curated interactions | 1,396 |
| Direction-resolvable eligible interactions | 1,000 |
| Significant directed interaction rows (BH-FDR < 0.05) | 28,143 |
| Unique ligand–receptor pairs among significant rows | 475 |

The significant directed rows represent sender–receiver cell-type combinations and should not be interpreted as 28,143 unique ligand–receptor pairs.

The full score output is approximately 272 MB and is therefore excluded from the repository. Full analysis results remain available locally and are summarized in the technical report and figures.

## Architecture

```mermaid
flowchart TD
    subgraph A["Historical ANN/CNN Experiments"]
        N["Six architecture notebooks"]
        M["Same-Fetus / Different-Fetus classification"]
        R["Historical metrics and plots"]
        N --> M --> R
    end

    subgraph B["Biological Analysis Pipeline"]
        D["Single-cell expression and metadata"]
        P["Sparse preprocessing"]
        DB["CellPhoneDB v2.0.0 resources"]
        L["Ligand–receptor complex handling"]
        S["Expression scoring"]
        T["Permutation testing and BH-FDR"]
        O["Saved biological results"]
        D --> P --> L
        DB --> L
        L --> S --> T --> O
    end

    R --> UI["Streamlit Dashboard"]
    O --> UI
```

The two research branches remain separate. The dashboard provides access to their respective saved outputs without treating the historical neural networks as biological communication predictors.

## Main Contributions

- Memory-bounded preprocessing of a large single-cell expression matrix using sparse representations.
- Barcode alignment and separation of cell-type and tissue-compartment metadata.
- CellPhoneDB v2.0.0 database integration and gene/protein identifier mapping.
- Multi-subunit ligand–receptor complex handling.
- Expression-based interaction scoring and permutation testing.
- Benjamini–Hochberg FDR correction.
- Bounded-memory analysis with checkpointing and result validation.
- Interactive Streamlit dashboard for biological exploration and historical model comparison.

## Biological Visualizations

The project includes six static figures generated from saved full-analysis outputs.

| Figure | Description |
|---|---|
| `pipeline_coverage.png` | Analysis coverage and interaction counts |
| `sender_receiver_heatmap.png` | Significant directed interaction counts |
| `cell_type_hubs.png` | Leading sender and receiver cell types |
| `compartment_crosstalk.png` | Tissue-compartment summary |
| `ligand_receptor_dotplot.png` | Ligand–receptor expression and significance |
| `top_ligand_receptor_pairs.png` | Leading ligand–receptor pairs |

See [`docs/figures/`](docs/figures/) for the visualizations.

## Historical ANN/CNN Experiments

Six architectures are preserved:

- LeNet
- AlexNet
- VGGNet
- ZFNet
- GoogLeNet
- ResNet

These experiments classify same-Fetus versus different-Fetus cell pairs. They are historical proxy experiments and are not a controlled benchmark of biological communication prediction.

Their original metrics and plots are retained separately under `results/original_cnn_results/`.

## Repository Structure

```text
CellComm/
├── CNN_ANN/
│   ├── cnn_models/
│   └── model_comparison/
├── configs/
├── dashboard/
├── docs/
│   └── figures/
├── results/
│   └── original_cnn_results/
├── src/
│   ├── preprocessing/
│   └── ligand_receptor/
├── tests/
├── README.md
└── .gitignore
```

Large raw inputs, sparse caches, full biological result exports, and unverified database contents are excluded from the public repository.

## Installation

Python 3.11 or later is recommended.

From the repository root:

```powershell
python -m pip install -r dashboard/requirements.txt
```

The historical CNN notebooks additionally require PyTorch and Seaborn. A compatible PyTorch installation depends on your system configuration.

## Dataset Setup

The public repository does not include:

- `Data/raw_data_10x.txt`
- `Data/meta_10x.txt`
- Generated sparse expression caches.

Obtain the matching human maternal–fetal interface single-cell dataset associated with Vento-Tormo et al. (2018), subject to the original data provider's terms.

The exact dataset accession and download URL have not yet been verified in this project. Confirm the source and file identity before running the analysis.

Place the files at:

```text
Data/
├── raw_data_10x.txt
└── meta_10x.txt
```

Do not commit raw data or generated caches.

## CellPhoneDB Database Setup and Attribution

CellComm uses curated CellPhoneDB v2.0.0 resources. The database contents are not bundled because their redistribution permission has not been verified.

Obtain the appropriate v2.0.0 resources from the [official CellPhoneDB data repository](https://github.com/ventolab/cellphonedb-data), review the applicable terms, and place the required files under:

```text
Data/database/cellphonedb_v2/
```

The database's licensing status is not established by the software licence. Do not assume that the original software licence grants permission to redistribute the database contents.

See [Database Integration](docs/DATABASE_INTEGRATION.md) for implementation and provenance details.

## Dashboard

CellComm includes a seven-page read-only Streamlit dashboard:

1. Overview
2. Cell Explorer
3. Ligand–Receptor Explorer
4. Communication Network
5. Model Comparison
6. Explainability
7. Reports

Launch from the project root:

```powershell
streamlit run dashboard/app.py
```

**Note:** A public checkout does not contain the complete biological dataset, database or full analysis outputs. The corresponding biological dashboard views require these resources to be obtained and configured locally. The historical model metrics and included static figures are available independently.

## Tests

Run the test suite from the project root:

```powershell
$env:PYTHONDONTWRITEBYTECODE='1'; python -m pytest -q -p no:cacheprovider
```

The latest recorded test result is 40 passed with one third-party deprecation warning.

## Limitations

- Transcript expression does not establish protein abundance or physical ligand–receptor binding.
- Spatial proximity and secretion are not directly measured.
- Cell-level permutations treat cells from the same Fetus as independent, which may underestimate biological dependence.
- With 1,000 permutations, the minimum empirical p-value is 1/1001. Many significant results reach this permutation floor, limiting fine-grained ranking.
- The implementation is CellPhoneDB-inspired and differs from the official v2.0.0 statistical procedure in documented respects.
- The historical ANN/CNN experiments have differences in configuration and are not a controlled architecture benchmark.
- Full biological reproducibility requires external data, database resources and saved analysis outputs.

## References

1. Vento-Tormo R, Efremova M, Botting RA, et al. *Single-cell reconstruction of the early maternal–fetal interface in humans*. Nature. 2018;563:347–353.

2. Efremova M, Vento-Tormo M, Teichmann SA, Vento-Tormo R. *CellPhoneDB: inferring cell–cell communication from combined expression of multi-subunit ligand–receptor complexes*. Nature Protocols. 2020;15:1484–1506. [https://doi.org/10.1038/s41596-020-0292-x](https://doi.org/10.1038/s41596-020-0292-x)

3. [CellPhoneDB data repository](https://github.com/ventolab/cellphonedb-data). Version 2.0.0 resources; redistribution terms remain unverified.

## Documentation

- [Final Technical Report](docs/FINAL_REPORT.md)
- [Analysis Methodology](docs/ANALYSIS_METHODOLOGY.md)
- [Database Integration](docs/DATABASE_INTEGRATION.md)
- [Statistical Audit](docs/STATISTICAL_AUDIT.md)
- [Full Analysis Results](docs/FULL_ANALYSIS_RESULTS.md)
- [Dashboard Results](docs/DASHBOARD_FULL_RESULTS.md)
- [Project Structure](docs/FINAL_PROJECT_STRUCTURE.md)
- [Dashboard Setup](dashboard/README.md)

---

**CellComm — Exploring transcript-expression-based cell–cell communication at the maternal–fetal interface.**