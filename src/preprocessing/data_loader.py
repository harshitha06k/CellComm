"""Memory-conscious readers for the genes-by-cells 10x TSV matrix."""
from __future__ import annotations

import json
import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import numpy as np
import pandas as pd
from scipy import sparse

from .data_validation import validate_cell_alignment, validate_count_chunk, validate_metadata


@dataclass(frozen=True)
class ExpressionChunk:
    genes: tuple[str, ...]
    counts: sparse.csr_matrix  # genes x expression columns


def load_metadata(path: str | Path, *, index_column: int | str = 0) -> pd.DataFrame:
    """Load metadata and preserve Fetus, location, final_cluster and annotation."""
    frame = pd.read_csv(path, sep="\t", index_col=index_column, low_memory=False)
    frame.index = frame.index.astype(str)
    validate_metadata(frame)
    return frame


def expression_cell_ids(path: str | Path, *, gene_index_column: int | str = 0) -> list[str]:
    """Read only the TSV header, not the 4.13 GB expression body."""
    with Path(path).open("r", encoding="utf-8", newline="") as handle:
        columns = next(csv.reader(handle, delimiter="\t"))
    if isinstance(gene_index_column, int):
        if gene_index_column < 0 or gene_index_column >= len(columns):
            raise ValueError("gene_index_column is outside the expression header")
        columns.pop(gene_index_column)
    else:
        if gene_index_column not in columns:
            raise ValueError(f"Gene index column {gene_index_column!r} is absent")
        columns.remove(gene_index_column)
    if len(set(columns)) != len(columns):
        raise ValueError("Expression matrix contains duplicate cell barcode columns")
    return [str(x) for x in columns]


def validate_expression_metadata_alignment(
    expression_path: str | Path,
    metadata: pd.DataFrame,
    *,
    gene_index_column: int | str = 0,
    strict: bool = True,
) -> dict[str, object]:
    cells = expression_cell_ids(expression_path, gene_index_column=gene_index_column)
    return validate_cell_alignment(metadata.index.astype(str), cells, strict=strict)


def iter_expression_chunks(
    path: str | Path,
    *,
    chunk_rows: int = 128,
    gene_index_column: int | str = 0,
) -> Iterator[ExpressionChunk]:
    """Stream gene rows into CSR chunks; peak dense parsing memory is bounded by chunk_rows."""
    if chunk_rows < 1:
        raise ValueError("chunk_rows must be positive")
    header = pd.read_csv(path, sep="\t", nrows=0).columns.tolist()
    if isinstance(gene_index_column, int):
        if gene_index_column < 0 or gene_index_column >= len(header):
            raise ValueError("gene_index_column is outside the expression header")
        gene_column = header[gene_index_column]
    else:
        gene_column = gene_index_column
        if gene_column not in header:
            raise ValueError(f"Gene index column {gene_column!r} is absent")
    numeric_dtypes = {column: np.float32 for column in header if column != gene_column}
    reader = pd.read_csv(
        path,
        sep="\t",
        index_col=gene_index_column,
        chunksize=chunk_rows,
        dtype=numeric_dtypes,
        low_memory=False,
    )
    for frame in reader:
        genes = tuple(frame.index.astype(str))
        dense = frame.to_numpy(dtype=np.float32, copy=False)
        validate_count_chunk(genes, dense)
        yield ExpressionChunk(genes, sparse.csr_matrix(dense, dtype=np.float32))


def write_sparse_cache(
    expression_path: str | Path,
    cache_dir: str | Path,
    *,
    chunk_rows: int = 128,
    gene_index_column: int | str = 0,
) -> dict[str, object]:
    """Read raw TSV once and persist compressed CSR row chunks plus a gene manifest.

    Cache is derived data and can be deleted/rebuilt. It is not created automatically.
    """
    dest = Path(cache_dir)
    dest.mkdir(parents=True, exist_ok=True)
    gene_names: list[str] = []
    chunks: list[str] = []
    nnz = 0
    for number, chunk in enumerate(
        iter_expression_chunks(expression_path, chunk_rows=chunk_rows, gene_index_column=gene_index_column)
    ):
        filename = f"counts_{number:05d}.npz"
        sparse.save_npz(dest / filename, chunk.counts, compressed=True)
        gene_names.extend(chunk.genes)
        chunks.append(filename)
        nnz += int(chunk.counts.nnz)
    if len(set(gene_names)) != len(gene_names):
        raise ValueError("Expression matrix has duplicate gene identifiers")
    manifest = {
        "format": "scipy-csr-row-chunks-v1",
        "source": str(Path(expression_path)),
        "chunk_rows": chunk_rows,
        "genes": gene_names,
        "chunks": chunks,
        "nnz": nnz,
        "n_genes": len(gene_names),
    }
    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    return manifest


def load_sparse_manifest(cache_dir: str | Path) -> dict[str, object]:
    """Read the small cache index without loading the expression matrix."""
    src = Path(cache_dir)
    manifest = json.loads((src / "manifest.json").read_text(encoding="utf-8"))
    return manifest


def iter_sparse_cache(cache_dir: str | Path) -> Iterator[ExpressionChunk]:
    """Load one persisted sparse chunk at a time, keeping cache RAM bounded."""
    src = Path(cache_dir)
    manifest = load_sparse_manifest(src)
    gene_offset = 0
    genes = manifest["genes"]
    for filename in manifest["chunks"]:
        matrix = sparse.load_npz(src / filename).tocsr()
        chunk_genes = tuple(genes[gene_offset : gene_offset + matrix.shape[0]])
        if len(chunk_genes) != matrix.shape[0]:
            raise ValueError("Sparse cache chunk rows do not match the gene manifest")
        gene_offset += matrix.shape[0]
        yield ExpressionChunk(chunk_genes, matrix)
    if gene_offset != manifest["n_genes"]:
        raise ValueError("Sparse cache chunk rows do not match the manifest")


def sparse_gene_statistics(
    matrices: Iterator[ExpressionChunk] | list[sparse.csr_matrix] | list[ExpressionChunk],
    cell_positions: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute per-gene mean and variance over selected cells, accounting for implicit zeros."""
    n = len(cell_positions)
    if n == 0:
        raise ValueError("At least one training cell is required")
    sums: list[np.ndarray] = []
    squares: list[np.ndarray] = []
    for chunk in matrices:
        matrix = chunk.counts if isinstance(chunk, ExpressionChunk) else chunk
        selected = matrix[:, cell_positions].astype(np.float64, copy=False)
        sums.append(np.asarray(selected.sum(axis=1)).ravel())
        squares.append(np.asarray(selected.multiply(selected).sum(axis=1)).ravel())
    total = np.concatenate(sums)
    mean = total / n
    variance = np.maximum(np.concatenate(squares) / n - mean**2, 0.0)
    return mean, variance


def sparse_selected_expression(
    matrices: Iterator[ExpressionChunk] | list[sparse.csr_matrix] | list[ExpressionChunk],
    genes: list[str],
    selected_genes: list[str],
    cell_positions: np.ndarray,
) -> sparse.csr_matrix:
    """Return selected genes x selected cells without densifying the full matrix."""
    gene_to_row = {gene: i for i, gene in enumerate(genes)}
    absent = [gene for gene in selected_genes if gene not in gene_to_row]
    if absent:
        raise ValueError(f"Selected genes absent from cache: {absent[:5]}")
    selected_order = {gene_to_row[gene]: i for i, gene in enumerate(selected_genes)}
    selected_rows: list[sparse.csr_matrix | None] = [None] * len(selected_genes)
    gene_offset = 0
    for chunk in matrices:
        matrix = chunk.counts if isinstance(chunk, ExpressionChunk) else chunk
        for local_row in range(matrix.shape[0]):
            output_row = selected_order.get(gene_offset + local_row)
            if output_row is not None:
                selected_rows[output_row] = matrix[local_row, cell_positions]
        gene_offset += matrix.shape[0]
    if gene_offset != len(genes):
        raise ValueError("Gene manifest length does not match sparse cache")
    if any(row is None for row in selected_rows):
        raise ValueError("Selected genes were not found in the sparse chunks")
    return sparse.vstack(selected_rows, format="csr")
