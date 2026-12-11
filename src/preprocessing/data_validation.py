"""Input and alignment validation for single-cell matrices."""
from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

REQUIRED_METADATA_COLUMNS = ("Fetus", "location", "final_cluster", "annotation")


def validate_metadata(metadata: pd.DataFrame) -> None:
    missing = [col for col in REQUIRED_METADATA_COLUMNS if col not in metadata.columns]
    if missing:
        raise ValueError(f"Metadata is missing required columns: {missing}")
    if metadata.index.hasnans or (metadata.index.astype(str).str.len().to_numpy() == 0).any():
        raise ValueError("Metadata cell barcode index contains missing or empty values")
    if metadata.index.has_duplicates:
        duplicates = metadata.index[metadata.index.duplicated()].unique()[:5].tolist()
        raise ValueError(f"Metadata contains duplicate cell barcodes: {duplicates}")
    if metadata.loc[:, REQUIRED_METADATA_COLUMNS].isna().any().any():
        null_columns = metadata.loc[:, REQUIRED_METADATA_COLUMNS].columns[
            metadata.loc[:, REQUIRED_METADATA_COLUMNS].isna().any()
        ].tolist()
        raise ValueError(f"Required metadata fields contain missing values: {null_columns}")


def validate_cell_alignment(
    metadata_cells: Sequence[str],
    expression_cells: Sequence[str],
    *,
    strict: bool = True,
) -> dict[str, object]:
    """Check barcode sets and return an explicit metadata-ordered alignment.

    Strict mode requires exact membership but permits a different column order;
    ``metadata_positions`` then supplies the expression column offsets in metadata order.
    """
    meta = pd.Index(metadata_cells, dtype="object")
    expr = pd.Index(expression_cells, dtype="object")
    if meta.has_duplicates:
        raise ValueError("Metadata cell barcodes are not unique")
    if expr.has_duplicates:
        raise ValueError("Expression matrix cell barcodes are not unique")
    expr_position = pd.Series(np.arange(len(expr)), index=expr)
    missing = meta.difference(expr)
    extra = expr.difference(meta)
    if strict and (len(missing) or len(extra)):
        raise ValueError(
            f"Cell barcode mismatch: {len(missing)} metadata cells absent from expression, "
            f"{len(extra)} expression cells absent from metadata; "
            f"examples missing={missing[:5].tolist()}, extra={extra[:5].tolist()}"
        )
    aligned = meta[meta.isin(expr)]
    positions = expr_position.loc[aligned].to_numpy(dtype=np.int64)
    return {
        "metadata_cells": len(meta),
        "expression_cells": len(expr),
        "matched_cells": len(aligned),
        "missing_from_expression": missing.tolist(),
        "extra_in_expression": extra.tolist(),
        "aligned_cells": aligned.to_numpy(),
        "metadata_positions": meta.get_indexer(aligned),
        "expression_positions": positions,
    }


def validate_count_chunk(genes: Sequence[str], values: np.ndarray) -> None:
    if values.ndim != 2 or values.shape[0] != len(genes):
        raise ValueError("Count chunk dimensions do not match gene identifiers")
    if not np.isfinite(values).all():
        raise ValueError("Expression chunk contains non-finite values")
    if np.any(values < 0):
        raise ValueError("Expression counts cannot be negative")
