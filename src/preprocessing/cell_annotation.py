"""Explicit annotation accessors and cell-type expression summaries."""
from __future__ import annotations

import numpy as np
import pandas as pd

from .data_validation import validate_metadata


def get_cell_labels(metadata: pd.DataFrame, *, field: str = "annotation") -> pd.Series:
    validate_metadata(metadata)
    if field not in {"annotation", "Fetus", "location", "final_cluster"}:
        raise ValueError(f"Unsupported metadata field: {field}")
    return metadata[field].copy()


def summarize_expression_by_annotation(
    cell_by_gene: np.ndarray,
    gene_names: list[str],
    metadata: pd.DataFrame,
    *,
    annotation_column: str = "annotation",
) -> pd.DataFrame:
    """Return cell-type mean and expressing fraction; rows of matrix follow metadata order."""
    validate_metadata(metadata)
    values = np.asarray(cell_by_gene)
    if values.ndim != 2 or values.shape != (len(metadata), len(gene_names)):
        raise ValueError("Expression matrix must be cells x genes in metadata order")
    if annotation_column not in metadata:
        raise ValueError(f"Annotation column {annotation_column!r} is absent")
    rows: list[dict[str, object]] = []
    labels = metadata[annotation_column].to_numpy()
    for cell_type in pd.unique(labels):
        block = values[labels == cell_type]
        means = block.mean(axis=0)
        fractions = (block > 0).mean(axis=0)
        rows.extend(
            {"annotation": cell_type, "gene": gene, "mean_expression": float(mean), "fraction_expressing": float(frac)}
            for gene, mean, frac in zip(gene_names, means, fractions)
        )
    return pd.DataFrame(rows)
