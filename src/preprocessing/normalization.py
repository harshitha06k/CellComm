"""Count normalization and train-fitted gene selection/scaling."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse


def normalize_counts_cpm_log1p(
    counts: np.ndarray | sparse.spmatrix,
    *,
    target_sum: float = 10_000.0,
) -> np.ndarray | sparse.csr_matrix:
    """Normalize genes x cells to target_sum per cell and apply log1p."""
    if target_sum <= 0:
        raise ValueError("target_sum must be positive")
    if sparse.issparse(counts):
        matrix = counts.tocsr().astype(np.float32, copy=True)
        if matrix.data.size and (not np.isfinite(matrix.data).all() or np.any(matrix.data < 0)):
            raise ValueError("Counts must be finite and nonnegative")
        library = np.asarray(matrix.sum(axis=0)).ravel()
        scale = np.divide(target_sum, library, out=np.zeros_like(library, dtype=np.float64), where=library > 0)
        matrix = (matrix @ sparse.diags(scale.astype(np.float32))).tocsr()
        np.log1p(matrix.data, out=matrix.data)
        return matrix
    matrix = np.asarray(counts, dtype=np.float32)
    if matrix.ndim != 2 or not np.isfinite(matrix).all() or np.any(matrix < 0):
        raise ValueError("Counts must be a finite nonnegative genes x cells matrix")
    library = matrix.sum(axis=0)
    scale = np.divide(target_sum, library, out=np.zeros_like(library), where=library > 0)
    return np.log1p(matrix * scale[None, :]).astype(np.float32, copy=False)


@dataclass
class TrainFittedGeneTransform:
    """Select high-variance genes and optionally standardize using training cells only."""

    top_genes: int = 200
    gene_scaling: str = "standard"
    selected_indices_: np.ndarray | None = None
    means_: np.ndarray | None = None
    scales_: np.ndarray | None = None

    def fit(self, normalized_counts: np.ndarray | sparse.spmatrix, gene_names: list[str]) -> "TrainFittedGeneTransform":
        if normalized_counts.shape[0] != len(gene_names):
            raise ValueError("Gene name count does not match expression rows")
        if self.top_genes < 1:
            raise ValueError("top_genes must be positive")
        if self.gene_scaling not in {"standard", "none"}:
            raise ValueError("gene_scaling must be 'standard' or 'none'")
        if sparse.issparse(normalized_counts):
            matrix = normalized_counts.tocsr()
            mean = np.asarray(matrix.mean(axis=1)).ravel()
            square_mean = np.asarray(matrix.multiply(matrix).mean(axis=1)).ravel()
            variance = np.maximum(square_mean - mean**2, 0.0)
        else:
            matrix = np.asarray(normalized_counts, dtype=np.float64)
            variance = matrix.var(axis=1)
        count = min(self.top_genes, len(gene_names))
        # Stable sort makes ties reproducible in source gene order.
        selected = np.argsort(variance, kind="stable")[-count:]
        selected.sort()
        self.selected_indices_ = selected
        if self.gene_scaling == "standard":
            selected_matrix = matrix[selected]
            if sparse.issparse(selected_matrix):
                means = np.asarray(selected_matrix.mean(axis=1)).ravel()
                means_sq = np.asarray(selected_matrix.multiply(selected_matrix).mean(axis=1)).ravel()
                scales = np.sqrt(np.maximum(means_sq - means**2, 0.0))
            else:
                means = selected_matrix.mean(axis=1)
                scales = selected_matrix.std(axis=1)
            self.means_ = means.astype(np.float32)
            self.scales_ = np.where(scales > 1e-8, scales, 1.0).astype(np.float32)
        return self

    def transform(self, normalized_counts: np.ndarray | sparse.spmatrix) -> np.ndarray:
        if self.selected_indices_ is None:
            raise RuntimeError("Transform must be fitted on training cells first")
        selected = normalized_counts[self.selected_indices_]
        dense = selected.toarray() if sparse.issparse(selected) else np.asarray(selected)
        result = dense.T.astype(np.float32, copy=False)
        if self.gene_scaling == "standard":
            result = (result - self.means_[None, :]) / self.scales_[None, :]
        return result.astype(np.float32, copy=False)

    def get_feature_names(self, gene_names: list[str]) -> list[str]:
        if self.selected_indices_ is None:
            raise RuntimeError("Transform must be fitted before requesting selected genes")
        return [gene_names[i] for i in self.selected_indices_]
