"""Read-only accessors for project outputs used by the dashboard."""
from __future__ import annotations

import json
import hashlib
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse


PROJECT_ROOT = Path(__file__).resolve().parents[1]
FULL_RUN = PROJECT_ROOT / "results" / "stage7_full_v2_1000perm"
TARGETED_RUN = PROJECT_ROOT / "results" / "stage5b_targeted" / "run_5perm_targetedgenes_corrected"
FALLBACK_RUN = PROJECT_ROOT / "results" / "stage4_smoke_retry"


def analysis_dir() -> Path:
    if (FULL_RUN / "analysis_summary.json").is_file():
        return FULL_RUN
    if (TARGETED_RUN / "analysis_summary.json").is_file():
        return TARGETED_RUN
    return FALLBACK_RUN


def read_json(path: Path) -> dict[str, Any]:
    if not path.is_file():
        return {}
    try:
        with path.open(encoding="utf-8") as handle:
            value = json.load(handle)
        return value if isinstance(value, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def read_csv(path: Path, *, low_memory: bool = False) -> pd.DataFrame:
    if not path.is_file():
        return pd.DataFrame()
    try:
        # The full directed score export is large and highly repetitive. Categorical
        # text columns substantially reduce its resident footprint; float64 is kept
        # for the saved statistics and numerical precision.
        dtype: dict[str, object] = {}
        if path.name == "interaction_scores.csv":
            dtype = {name: "category" for name in (
                "sender_cell_type", "receiver_cell_type", "ligand", "receptor",
                "ligand_subunits", "receptor_subunits", "ligand_genes", "receptor_genes",
                "database_interaction_id", "status")}
            dtype["development_only_subset"] = "boolean"
        elif path.name == "expression_summary.csv":
            dtype = {name: "category" for name in ("cell_type", "gene_id", "mapping_status", "ensembl_id")}
            dtype["passes_expression_threshold"] = "boolean"
        return pd.read_csv(path, low_memory=low_memory, dtype=dtype or None)
    except (OSError, pd.errors.ParserError, UnicodeDecodeError):
        return pd.DataFrame()


def analysis_artifacts() -> dict[str, Path]:
    root = analysis_dir()
    return {
        "interaction_scores": root / "interaction_scores.csv",
        "interaction_coverage": root / "interaction_coverage.csv",
        "significant_interactions": root / "significant_interactions.csv",
        "analysis_summary": root / "analysis_summary.json",
        "expression_summary": root / "preprocessed" / "expression_summary.csv",
        "expression_coverage": root / "preprocessed" / "expression_coverage.json",
        "gene_expression": root / "preprocessed" / "database_gene_expression.npz",
        "gene_ids": root / "preprocessed" / "database_gene_ids.json",
        "cell_ids": root / "preprocessed" / "cell_ids.json",
        "analysis_config": PROJECT_ROOT / "configs" / "full_analysis_v2.json",
    }


def load_project_inventory() -> dict[str, int]:
    """Read lightweight metadata/selection manifests, never raw counts."""
    metadata_path = PROJECT_ROOT / "Data" / "meta_10x.txt"
    full_cells = annotation_types = 0
    if metadata_path.is_file():
        try:
            metadata = pd.read_csv(metadata_path, sep="\t", index_col=0, low_memory=False)
            full_cells = len(metadata)
            annotation_types = int(metadata["annotation"].nunique()) if "annotation" in metadata else 0
        except (OSError, ValueError, KeyError, pd.errors.ParserError):
            pass
    expression_coverage = read_json(analysis_artifacts()["expression_coverage"])
    return {"project_cells": full_cells,
            "project_gene_rows": int(expression_coverage.get("expression_gene_rows", 0)),
            "project_cell_types": annotation_types}


def load_model_results() -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    results_root = PROJECT_ROOT / "results" / "original_cnn_results"
    for result_path in sorted(results_root.glob("*/CellPhoneDB_ANN_*_results.json")):
        result = read_json(result_path)
        architecture = str(result.get("cnn", {}).get("model", result_path.parent.name))
        for model_role, key in (("ANN", "ann"), (architecture, "cnn")):
            metrics = result.get(key, {})
            if not isinstance(metrics, dict):
                continue
            rows.append({
                "architecture": architecture,
                "model": model_role,
                "source_file": result_path.relative_to(PROJECT_ROOT).as_posix(),
                "accuracy": _metric(metrics, "Accuracy"),
                "precision": _metric(metrics, "Precision"),
                "recall": _metric(metrics, "Recall"),
                "f1": _metric(metrics, "F1"),
            })
    return pd.DataFrame(rows)


def _metric(metrics: dict[str, Any], name: str) -> float:
    try:
        value = float(metrics[name])
        return value if np.isfinite(value) else np.nan
    except (KeyError, TypeError, ValueError):
        return np.nan


def load_cell_type_counts() -> pd.DataFrame:
    """Count annotations for exactly the cells used by the selected saved run."""
    artifacts = analysis_artifacts()
    if not artifacts["cell_ids"].is_file():
        return pd.DataFrame(columns=["cell_type", "cells"])
    try:
        cell_ids = [str(x) for x in json.loads(artifacts["cell_ids"].read_text(encoding="utf-8"))]
    except (OSError, json.JSONDecodeError):
        return pd.DataFrame(columns=["cell_type", "cells"])
    metadata_path = PROJECT_ROOT / "Data" / "meta_10x.txt"
    if not metadata_path.is_file():
        return pd.DataFrame(columns=["cell_type", "cells"])
    try:
        # The source has an extra barcode field relative to its header; loading
        # with index_col=0 preserves Stage 2's validated column interpretation.
        meta = pd.read_csv(metadata_path, sep="\t", index_col=0, dtype=str, low_memory=False)
        labels = meta.reindex(cell_ids)["annotation"].dropna()
        if labels.empty or labels.index.nunique() != len(cell_ids):
            return pd.DataFrame(columns=["cell_type", "cells"])
        return labels.value_counts().rename_axis("cell_type").rename("cells").reset_index()
    except (OSError, ValueError, KeyError, pd.errors.ParserError):
        return pd.DataFrame(columns=["cell_type", "cells"])


def load_sparse_expression() -> tuple[sparse.csr_matrix | None, list[str]]:
    artifacts = analysis_artifacts()
    try:
        matrix = sparse.load_npz(artifacts["gene_expression"]).tocsr()
        gene_ids = json.loads(artifacts["gene_ids"].read_text(encoding="utf-8"))
        if matrix.shape[0] != len(gene_ids) or not np.isfinite(matrix.data).all():
            return None, []
        return matrix, [str(x) for x in gene_ids]
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None, []


def original_plot_paths() -> list[Path]:
    # Prefer the current CNN_ANN archive locations; include result-folder plots
    # that have no counterpart there, but avoid duplicate gallery entries.
    roots = [PROJECT_ROOT / "CNN_ANN" / "model_comparison",
             PROJECT_ROOT / "results" / "original_cnn_results"]
    unique: dict[str, Path] = {}
    for root in roots:
        for path in sorted(root.rglob("*.png")):
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            unique.setdefault(digest, path)
    return sorted(unique.values())


def biological_figure_paths() -> list[Path]:
    """Return static biological summary figures saved under docs/figures/."""
    fig_dir = PROJECT_ROOT / "docs" / "figures"
    if not fig_dir.is_dir():
        return []
    return sorted(fig_dir.glob("*.png"))


def _aligned_metadata() -> pd.DataFrame:
    """Load metadata strictly aligned to the saved analysis cell_ids.json order."""
    artifacts = analysis_artifacts()
    if not artifacts["cell_ids"].is_file():
        return pd.DataFrame()
    metadata_path = PROJECT_ROOT / "Data" / "meta_10x.txt"
    if not metadata_path.is_file():
        return pd.DataFrame()
    try:
        cell_ids = [str(x) for x in json.loads(artifacts["cell_ids"].read_text(encoding="utf-8"))]
        meta = pd.read_csv(metadata_path, sep="\t", index_col=0, dtype=str, low_memory=False)
        aligned = meta.reindex(cell_ids)
        if aligned.empty or aligned.index.isna().any() or aligned["annotation"].isna().any():
            return pd.DataFrame()
        if aligned.index.nunique() != len(cell_ids):
            return pd.DataFrame()
        return aligned
    except (OSError, ValueError, KeyError, json.JSONDecodeError, pd.errors.ParserError):
        return pd.DataFrame()


def load_compartment_counts() -> pd.DataFrame:
    """Count aligned analyzed cells across tissue compartments (location)."""
    aligned = _aligned_metadata()
    if aligned.empty or "location" not in aligned.columns:
        return pd.DataFrame(columns=["location", "cells"])
    counts = aligned["location"].dropna().value_counts()
    return counts.rename_axis("location").rename("cells").reset_index()


def load_cell_type_compartments() -> pd.DataFrame:
    """Summarize each annotation cell type's distribution across locations."""
    aligned = _aligned_metadata()
    if aligned.empty or "location" not in aligned.columns or "annotation" not in aligned.columns:
        return pd.DataFrame(columns=["cell_type", "cells", "primary_compartment", "primary_share"])
    ct = pd.crosstab(aligned["annotation"], aligned["location"])
    rows: list[dict[str, object]] = []
    for cell_type, counts in ct.iterrows():
        total = int(counts.sum())
        if total <= 0:
            continue
        # Deterministic modal location (tie-break alphabetically).
        ordered = sorted(counts.items(), key=lambda item: (-int(item[1]), str(item[0])))
        primary_loc, primary_count = ordered[0]
        row: dict[str, object] = {
            "cell_type": str(cell_type),
            "cells": total,
            "primary_compartment": str(primary_loc),
            "primary_share": float(primary_count / total),
        }
        for loc in ("Decidua", "Placenta", "Blood"):
            row[loc] = int(counts.get(loc, 0))
        rows.append(row)
    return pd.DataFrame(rows).sort_values("cell_type").reset_index(drop=True)


def load_gene_symbol_mappings() -> dict[str, Any]:
    """Load verified UniProt/Ensembl -> gene_name mappings from CellPhoneDB v2.0.0."""
    db_dir = PROJECT_ROOT / "Data" / "database" / "cellphonedb_v2"
    gene_path = db_dir / "gene_input.csv"
    complex_path = db_dir / "complex_input.csv"
    ensembl_to_symbol: dict[str, str] = {}
    ambiguous_ensembl: dict[str, list[str]] = {}
    uniprot_to_symbol: dict[str, str] = {}
    ambiguous_uniprot: dict[str, list[str]] = {}
    complex_names: set[str] = set()
    complex_subunits: dict[str, list[str]] = {}

    if gene_path.is_file():
        genes = pd.read_csv(gene_path, dtype=str, keep_default_na=False)
        for ens, grp in genes.groupby("ensembl"):
            names = sorted({n.strip() for n in grp["gene_name"] if n.strip()})
            if len(names) == 1:
                ensembl_to_symbol[str(ens)] = names[0]
            elif len(names) > 1:
                ambiguous_ensembl[str(ens)] = names
        for uni, grp in genes.groupby("uniprot"):
            names = sorted({n.strip() for n in grp["gene_name"] if n.strip()})
            if len(names) == 1:
                uniprot_to_symbol[str(uni)] = names[0]
            elif len(names) > 1:
                ambiguous_uniprot[str(uni)] = names

    if complex_path.is_file():
        complexes = pd.read_csv(complex_path, dtype=str, keep_default_na=False)
        for row in complexes.itertuples(index=False):
            cname = str(row.complex_name).strip()
            if not cname:
                continue
            complex_names.add(cname)
            subs = [str(getattr(row, f"uniprot_{i}", "")).strip() for i in range(1, 5)]
            complex_subunits[cname] = [s for s in subs if s]

    return {
        "ensembl_to_symbol": ensembl_to_symbol,
        "ambiguous_ensembl": ambiguous_ensembl,
        "uniprot_to_symbol": uniprot_to_symbol,
        "ambiguous_uniprot": ambiguous_uniprot,
        "complex_names": complex_names,
        "complex_subunits": complex_subunits,
    }


def resolve_partner_symbol(
    partner: object,
    ensembl_ids: object = None,
    mappings: dict[str, Any] | None = None,
) -> dict[str, str]:
    """Resolve a CellPhoneDB partner identifier to a verified human-readable label.

    Never guesses symbols: multi-gene UniProt entries stay explicitly marked
    as ambiguous unless the row's mapped Ensembl ID resolves to one gene_name.
    """
    text = "" if partner is None or (isinstance(partner, float) and np.isnan(partner)) else str(partner).strip()
    if not text or text.lower() == "nan":
        return {"symbol": "", "label": "Unavailable", "status": "unavailable"}
    if mappings is None:
        mappings = load_gene_symbol_mappings()

    if text in mappings.get("complex_names", set()):
        return {"symbol": text, "label": text, "status": "complex"}

    ens_text = "" if ensembl_ids is None or (isinstance(ensembl_ids, float) and np.isnan(ensembl_ids)) else str(ensembl_ids).strip()
    if ens_text and ens_text.lower() != "nan":
        ens_list = [e.strip() for e in ens_text.split(";") if e.strip()]
        e2s = mappings.get("ensembl_to_symbol", {})
        resolved = sorted({e2s[e] for e in ens_list if e in e2s})
        if len(resolved) == 1 and len(resolved) <= len(ens_list):
            # All mapped Ensembl entries agree on one verified gene symbol.
            if all(e in e2s for e in ens_list):
                return {"symbol": resolved[0], "label": f"{resolved[0]} ({text})", "status": "mapped"}

    u2s = mappings.get("uniprot_to_symbol", {})
    if text in u2s:
        sym = u2s[text]
        return {"symbol": sym, "label": f"{sym} ({text})", "status": "mapped"}

    amb = mappings.get("ambiguous_uniprot", {})
    if text in amb:
        joined = "/".join(amb[text])
        return {"symbol": joined, "label": f"{joined} [ambiguous] ({text})", "status": "ambiguous"}

    return {"symbol": "", "label": f"{text} [unmapped]", "status": "unmapped"}


def format_subunit_symbols(
    subunits: object,
    ensembl_ids: object = None,
    mappings: dict[str, Any] | None = None,
) -> str:
    """Format semicolon-separated UniProt subunits with verified gene symbols."""
    sub_text = "" if subunits is None or (isinstance(subunits, float) and np.isnan(subunits)) else str(subunits).strip()
    if not sub_text or sub_text.lower() == "nan":
        return "Unavailable"
    if mappings is None:
        mappings = load_gene_symbol_mappings()
    parts = [p.strip() for p in sub_text.split(";") if p.strip()]
    ens_text = "" if ensembl_ids is None or (isinstance(ensembl_ids, float) and np.isnan(ensembl_ids)) else str(ensembl_ids).strip()
    ens_list = [e.strip() for e in ens_text.split(";") if e.strip()] if ens_text and ens_text.lower() != "nan" else []
    formatted: list[str] = []
    for idx, uni in enumerate(parts):
        ens_hint = ens_list[idx] if len(ens_list) == len(parts) else None
        formatted.append(resolve_partner_symbol(uni, ens_hint, mappings)["label"])
    return "; ".join(formatted)
