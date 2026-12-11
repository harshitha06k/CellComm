# Original CNN Experiments

This folder currently contains six architecture notebooks in `cnn_models/`, historical JSON metrics alongside those notebooks, and original comparison/architecture plots in `model_comparison/`. The dashboard reads the authoritative six metric files from the matching architecture folders in `../results/original_cnn_results/` and reads original plots from both locations.

The original experiment label is same-Fetus/different-Fetus proxy classification. These experiments are separate from the CellPhoneDB transcript-expression analysis.

The top-level `ORGANIZATION_MANIFEST.json` is a historical relocation record from an earlier folder layout. Its planned `original_experiments/` destinations and `stage2_preservation/` references do not describe the current tree; use `../docs/FINAL_PROJECT_STRUCTURE.md` for the fresh audit.

**Notebook path status:** Notebooks were not executed (no retraining performed). Their `PROJECT_ROOT` discovery was updated to require both `Data/raw_data_10x.txt` and `Data/meta_10x.txt` so launching from `CNN_ANN/` or `CNN_ANN/cnn_models/` does not select the metadata-only `CNN_ANN/Data/` copy, and `MODEL_COMPARISON_RESULTS_DIR` now points to `CNN_ANN/model_comparison`.
