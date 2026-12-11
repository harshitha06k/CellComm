"""Chunked cell-type expression summaries and database-gene extraction."""
from __future__ import annotations

import json
import re
import hashlib
import os
import shutil
import time
from datetime import datetime
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd
from scipy import sparse

from src.preprocessing.data_loader import (
    expression_cell_ids,
    iter_sparse_cache,
    load_metadata,
    load_sparse_manifest,
    validate_expression_metadata_alignment,
    write_sparse_cache,
)
from src.preprocessing.data_validation import validate_cell_alignment
from src.ligand_receptor.database_loader import CellPhoneDBTables, map_dataset_identifiers

_ENSEMBL = re.compile(r"(ENSG\d+(?:\.\d+)?)$")


def _timed(profile: bool, stage: str, started: float) -> None:
    if profile:
        print(f"[profile] {stage}: {time.perf_counter() - started:.3f}s", flush=True)


def _require_cache_space(cache_parent: Path, source_path: Path, selected_cells: int,
                         total_cells: int) -> tuple[int, int]:
    """Check capacity before any cache directory or file is created."""
    probe = cache_parent
    while not probe.exists() and probe != probe.parent:
        probe = probe.parent
    free = shutil.disk_usage(probe).free
    source_bytes = source_path.stat().st_size
    fraction = min(1.0, selected_cells / max(total_cells, 1))
    # Reserve a safety margin for sparse arrays, zip overhead, and manifests.
    required = max(64 * 1024**2, int(source_bytes * fraction * 4 + 64 * 1024**2))
    if selected_cells >= total_cells:
        required = max(512 * 1024**2, int(source_bytes * 0.5))
    if free < required:
        raise OSError(
            f"Insufficient disk space for sparse cache under {cache_parent}: "
            f"{free / 1024**3:.2f} GiB free, approximately {required / 1024**3:.2f} GiB required. "
            "Free space on C: or reuse a complete cache before retrying."
        )
    return free, required


def _quarantine_incomplete_cache(cache_root: Path, subset_cache: Path | None = None, *,
                                 expected_source: Path | None = None,
                                 expected_subset_signature: str | None = None,
                                 expected_subset_genes: list[str] | None = None) -> list[str]:
    """Move only recognized incomplete derived-cache files into a preserved folder."""
    moved: list[str] = []
    candidates: list[tuple[Path, list[Path]]] = []
    if cache_root.exists():
        manifest_path = cache_root / "manifest.json"
        chunk_files = list(cache_root.glob("counts_*.npz"))
        if chunk_files or manifest_path.exists():
            valid = False
            if manifest_path.is_file():
                try:
                    manifest = load_sparse_manifest(cache_root)
                    valid = (len(manifest.get("genes", [])) == manifest.get("n_genes")
                             and bool(manifest.get("chunks"))
                             and all((cache_root / item).is_file() for item in manifest["chunks"])
                             and (expected_source is None or Path(manifest.get("source", "")).resolve() == expected_source.resolve()))
                    if valid:
                        first = sparse.load_npz(cache_root / manifest["chunks"][0])
                        valid = first.shape[1] > 0
                except (OSError, ValueError, KeyError, json.JSONDecodeError):
                    valid = False
            if not valid:
                candidates.append((cache_root, chunk_files + ([manifest_path] if manifest_path.exists() else [])))
    if subset_cache is not None and subset_cache.exists():
        manifest_path = subset_cache / "manifest.json"
        cache_file = subset_cache / "counts.npz"
        valid = False
        if manifest_path.is_file() and cache_file.is_file():
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                matrix = sparse.load_npz(cache_file)
                valid = (manifest.get("signature") == expected_subset_signature
                         and manifest.get("signature") is not None
                         and matrix.shape[0] == manifest.get("n_genes")
                         and len(set(manifest.get("genes", []))) == len(manifest.get("genes", []))
                         and matrix.shape[1] == len(manifest.get("cell_ids", []))
                         and (expected_subset_genes is None
                              or manifest.get("selected_ensembl_ids") == expected_subset_genes)
                         and len(manifest.get("library_sizes", [])) == len(manifest.get("cell_ids", [])))
            except (OSError, ValueError, KeyError, json.JSONDecodeError):
                valid = False
        if not valid:
            candidates.append((subset_cache, list(subset_cache.iterdir())))
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    for source, files in candidates:
        if source == subset_cache:
            if not files:
                # Empty incomplete directory is safe to reuse; it contains no data.
                continue
            destination = source.with_name(f"incomplete_{source.name}_{stamp}")
            os.replace(source, destination)
            moved.append(str(destination))
        else:
            destination = cache_root / f"incomplete_full_{stamp}"
            destination.mkdir(exist_ok=False)
            for path in files:
                os.replace(path, destination / path.name)
            moved.append(str(destination))
    return moved


def _prepare_selected_cells(
    expression_path: Path,
    metadata: pd.DataFrame,
    cell_ids_all: list[str],
    chosen: np.ndarray,
    labels: np.ndarray,
    database: CellPhoneDBTables,
    output_dir: Path,
    cache_root: Path,
    *,
    chunk_rows: int,
    target_sum: float,
    expression_threshold: float,
    random_seed: int,
    max_genes: int | None,
    target_gene_ids: list[str] | None,
    profile: bool,
) -> ExpressionPreparation:
    """Read/cache only selected cell columns while retaining full-library totals."""
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise FileExistsError(f"Refusing to overwrite nonempty analysis output directory: {output_dir}")
    selected_cells = [cell_ids_all[i] for i in chosen]
    gene_selection_started = time.perf_counter()
    selected_ensembl = (sorted(set(str(x).strip() for x in target_gene_ids if str(x).strip()))
                        if target_gene_ids is not None
                        else sorted(set(database.genes.ensembl.dropna().astype(str))))
    if target_gene_ids is not None:
        if not selected_ensembl:
            raise ValueError("target_gene_ids must contain at least one Ensembl identifier")
        known = set(database.genes.ensembl.dropna().astype(str))
        unknown = sorted(set(selected_ensembl) - known)
        if unknown:
            raise ValueError(f"Target genes are not present in CellPhoneDB v2.0.0: {unknown[:10]}")
    if max_genes is not None:
        if max_genes < 1:
            raise ValueError("max_genes must be positive")
        selected_ensembl = selected_ensembl[:max_genes]
    _timed(profile, "gene selection configuration", gene_selection_started)
    signature = hashlib.sha256(json.dumps({
        "source": str(expression_path.resolve()), "size": expression_path.stat().st_size,
        "mtime_ns": expression_path.stat().st_mtime_ns, "cells": selected_cells,
        "genes": selected_ensembl, "chunk_rows": chunk_rows,
    }, sort_keys=True).encode()).hexdigest()[:20]
    subset_cache = cache_root / f"subset_{signature}"
    manifest_path = subset_cache / "manifest.json"
    cache_started = time.perf_counter()
    raw_matrix = None
    genes: list[str] = []
    library_sizes = None
    source_scan_started = time.perf_counter()
    if manifest_path.is_file():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            matrix_path = subset_cache / "counts.npz"
            if (manifest.get("signature") == signature and matrix_path.is_file()
                    and len(manifest.get("genes", [])) == manifest.get("n_genes")):
                raw_matrix = sparse.load_npz(matrix_path).tocsr()
                genes = list(manifest["genes"])
                library_sizes = np.asarray(manifest["library_sizes"], dtype=np.float64)
                expected_genes_valid = (target_gene_ids is None
                                        or manifest.get("selected_ensembl_ids") == selected_ensembl)
                if expected_genes_valid and target_gene_ids is not None:
                    cached_mapping = map_dataset_identifiers(genes, database)
                    cached_ensembl = {ens for result in cached_mapping.itertuples(index=False)
                                      if result.mapping_status == "mapped"
                                      for ens in result.candidate_ensembl}
                    expected_genes_valid = cached_ensembl == set(selected_ensembl)
                if raw_matrix.shape != (len(genes), len(selected_cells)) or len(library_sizes) != len(selected_cells):
                    raw_matrix = None
                elif (manifest.get("cell_ids") != selected_cells or len(set(genes)) != len(genes)
                      or not np.isfinite(library_sizes).all() or np.any(library_sizes < 0)
                      or not np.isfinite(raw_matrix.data).all() or np.any(raw_matrix.data < 0)
                      or not expected_genes_valid):
                    raw_matrix = None
        except (OSError, ValueError, KeyError, json.JSONDecodeError):
            raw_matrix = None
    cache_hit = raw_matrix is not None
    if raw_matrix is None:
        # A manifest may have been readable even when its matrix or signature
        # was invalid. Do not carry its gene labels into a rebuilt cache.
        genes = []
        library_sizes = None
        free_bytes, required_bytes = _require_cache_space(
            cache_root, expression_path, len(selected_cells), len(cell_ids_all))
        if profile:
            print(f"[profile] cache capacity: {free_bytes / 1024**3:.2f} GiB free; "
                  f"estimated requirement {required_bytes / 1024**3:.2f} GiB", flush=True)
        quarantined = _quarantine_incomplete_cache(cache_root, subset_cache,
                                                   expected_source=expression_path,
                                                   expected_subset_signature=signature,
                                                   expected_subset_genes=selected_ensembl if target_gene_ids is not None else None)
        if profile and quarantined:
            print(f"[profile] quarantined incomplete cache(s): {', '.join(quarantined)}", flush=True)
        cache_root.mkdir(parents=True, exist_ok=True)
        selected_set = set(selected_ensembl)
        raw_blocks: list[sparse.csr_matrix] = []
        library_sizes = np.zeros(len(selected_cells), dtype=np.float64)
        gene_filter_seconds = 0.0
        full_manifest = cache_root / "manifest.json"
        reuse_full = False
        if full_manifest.is_file():
            try:
                full = load_sparse_manifest(cache_root)
                source = Path(full.get("source", "")).resolve()
                reuse_full = (source == expression_path.resolve()
                              and len(full.get("genes", [])) == full.get("n_genes")
                              and bool(full.get("chunks"))
                              and all((cache_root / name).is_file() for name in full["chunks"]))
            except (OSError, ValueError, KeyError, json.JSONDecodeError):
                reuse_full = False
        if reuse_full:
            # Reuse each valid full-cache chunk once; only selected columns are
            # retained in memory. All genes still contribute to library totals.
            for chunk in iter_sparse_cache(cache_root):
                if chunk.counts.shape[1] != len(cell_ids_all):
                    raise ValueError("Sparse cache cell columns do not align with the current expression header")
                block = chunk.counts[:, chosen].tocsr()
                library_sizes += np.asarray(block.sum(axis=0)).ravel()
                if max_genes is None and target_gene_ids is None:
                    raw_blocks.append(block); genes.extend(chunk.genes)
                else:
                    filter_started = time.perf_counter()
                    mapped = map_dataset_identifiers(list(chunk.genes), database)
                    keep = [i for i, row in enumerate(mapped.itertuples(index=False))
                            if row.mapping_status == "mapped" and len(row.candidate_ensembl) == 1
                            and row.candidate_ensembl[0] in selected_set]
                    if keep:
                        raw_blocks.append(block[keep, :]); genes.extend(chunk.genes[i] for i in keep)
                    gene_filter_seconds += time.perf_counter() - filter_started
            _timed(profile, "dataset loading from valid sparse cache", source_scan_started)
        else:
            header = pd.read_csv(expression_path, sep="\t", nrows=0).columns.tolist()
            # usecols avoids converting the other ~64k cell columns. The TSV
            # still needs a sequential byte scan because it has no row index.
            dtypes = {cell: np.float32 for cell in selected_cells}
            reader = pd.read_csv(expression_path, sep="\t", usecols=[header[0], *selected_cells],
                                 index_col=0, chunksize=chunk_rows, dtype=dtypes, low_memory=False)
            for frame in reader:
                frame = frame.loc[:, selected_cells]
                block = sparse.csr_matrix(frame.to_numpy(dtype=np.float32, copy=False))
                library_sizes += np.asarray(block.sum(axis=0)).ravel()
                block_genes = frame.index.astype(str).tolist()
                if max_genes is None and target_gene_ids is None:
                    raw_blocks.append(block); genes.extend(block_genes)
                else:
                    filter_started = time.perf_counter()
                    mapped = map_dataset_identifiers(block_genes, database)
                    keep = [i for i, row in enumerate(mapped.itertuples(index=False))
                            if row.mapping_status == "mapped" and len(row.candidate_ensembl) == 1
                            and row.candidate_ensembl[0] in selected_set]
                    if keep:
                        raw_blocks.append(block[keep, :]); genes.extend(block_genes[i] for i in keep)
                    gene_filter_seconds += time.perf_counter() - filter_started
            _timed(profile, "dataset loading (selected TSV columns)", source_scan_started)
        if max_genes is not None:
            _timed(profile, "gene selection while streaming", time.perf_counter() - gene_filter_seconds)
        raw_matrix = sparse.vstack(raw_blocks, format="csr") if raw_blocks else sparse.csr_matrix((0, len(selected_cells)), dtype=np.float32)
        subset_cache.mkdir(parents=True, exist_ok=True)
        persistence_started = time.perf_counter()
        sparse.save_npz(subset_cache / "counts.npz", raw_matrix, compressed=True)
        (subset_cache / "manifest.json").write_text(json.dumps({
            "signature": signature, "n_genes": len(genes), "genes": genes,
            "selected_ensembl_ids": selected_ensembl,
            "library_sizes": library_sizes.tolist(), "cell_ids": selected_cells,
            "cache_kind": "selected-cell-derived-sparse-cache",
        }), encoding="utf-8")
        _timed(profile, "sparse-cache persistence", persistence_started)
    _timed(profile, "sparse-cache loading/building (selected columns)", cache_started)
    if profile:
        mode = "reused cached selected-cell sparse matrix" if cache_hit else "built from selected TSV columns"
        print(f"[profile] sparse-cache mode: {mode}", flush=True)

    if len(set(genes)) != len(genes):
        raise ValueError("Expression matrix contains duplicate gene identifiers")
    expression_started = time.perf_counter()
    normalized = normalize_with_library_sizes(raw_matrix, library_sizes, target_sum=target_sum)
    summary = summarize_cell_type_expression(normalized, genes, labels, raw_counts=raw_matrix,
                                             expression_threshold=expression_threshold)
    mapping = map_dataset_identifiers(genes, database)
    statuses = dict(zip(mapping.expression_id, mapping.mapping_status))
    candidates = dict(zip(mapping.expression_id, mapping.candidate_ensembl))
    summary["mapping_status"] = summary.gene_id.map(statuses).fillna("unmapped")
    summary["ensembl_id"] = summary.gene_id.map(
        lambda gene: candidates.get(gene, ())[0]
        if statuses.get(gene) == "mapped" and len(candidates.get(gene, ())) == 1 else "")
    map_rows = [i for i, gene in enumerate(genes)
                if statuses.get(gene) == "mapped" and len(candidates.get(gene, ())) == 1]
    ensembl = [candidates[genes[i]][0] for i in map_rows]
    if len(set(ensembl)) != len(ensembl):
        raise ValueError("Multiple expression rows mapped to the same Ensembl ID; resolve duplicates before analysis")
    gene_expression = normalized[map_rows, :].tocsr()
    _timed(profile, "expression aggregation", expression_started)
    output_started = time.perf_counter()
    summary.to_csv(output_dir / "expression_summary.csv", index=False)
    sparse.save_npz(output_dir / "database_gene_expression.npz", gene_expression, compressed=True)
    (output_dir / "database_gene_ids.json").write_text(json.dumps(ensembl, indent=2), encoding="utf-8")
    (output_dir / "cell_ids.json").write_text(json.dumps(selected_cells, indent=2), encoding="utf-8")
    db_ids = set(database.genes.ensembl.dropna().astype(str))
    found = db_ids.intersection(ensembl)
    coverage = {"database_version": "v2.0.0", "cell_type_column": "annotation",
                "expression_cells": len(selected_cells), "cell_types": int(pd.unique(labels).size),
                "expression_gene_rows": len(genes), "mapped_expression_gene_rows": len(ensembl),
                "database_unique_ensembl_ids": len(db_ids), "database_ensembl_ids_found": len(found),
                "database_gene_coverage_fraction": len(found) / max(1, len(db_ids)),
                "expression_threshold_percent": expression_threshold,
                "normalization": "full-library CPM-like scaling then log1p", "target_sum": target_sum,
                "random_seed": random_seed, "max_cells": len(selected_cells), "max_genes": max_genes,
                "development_gene_subset": max_genes is not None or target_gene_ids is not None,
                "targeted_gene_count": len(selected_ensembl) if target_gene_ids is not None else None,
                "targeted_gene_list": target_gene_ids is not None,
                "strict_barcode_alignment": True}
    (output_dir / "expression_coverage.json").write_text(json.dumps(coverage, indent=2), encoding="utf-8")
    _timed(profile, "output writing (preprocessing artifacts)", output_started)
    return ExpressionPreparation(gene_expression, tuple(ensembl), labels, tuple(selected_cells), coverage)


@dataclass(frozen=True)
class ExpressionPreparation:
    gene_expression: sparse.csr_matrix  # database Ensembl genes x selected cells
    gene_ids: tuple[str, ...]
    cell_labels: np.ndarray
    cell_ids: tuple[str, ...]
    coverage: dict[str, object]


def normalize_with_library_sizes(
    raw_counts: sparse.spmatrix,
    library_sizes: np.ndarray,
    *,
    target_sum: float = 10_000.0,
) -> sparse.csr_matrix:
    """Apply per-cell CPM-like scaling and log1p using full-matrix library sizes."""
    if target_sum <= 0:
        raise ValueError("target_sum must be positive")
    matrix = raw_counts.tocsr().astype(np.float32, copy=True)
    library = np.asarray(library_sizes, dtype=np.float64)
    if matrix.shape[1] != len(library):
        raise ValueError("Library-size vector must match the expression cell columns")
    if not np.isfinite(library).all() or np.any(library < 0):
        raise ValueError("Library sizes must be finite and nonnegative")
    factors = np.divide(target_sum, library, out=np.zeros_like(library), where=library > 0)
    normalized = (matrix @ sparse.diags(factors.astype(np.float32))).tocsr()
    np.log1p(normalized.data, out=normalized.data)
    return normalized


def summarize_cell_type_expression(
    normalized_expression: sparse.spmatrix | np.ndarray,
    gene_ids: list[str] | tuple[str, ...],
    cell_labels: np.ndarray | list[str],
    *,
    raw_counts: sparse.spmatrix | np.ndarray | None = None,
    expression_threshold: float = 10.0,
) -> pd.DataFrame:
    """Compute mean normalized expression and percent of cells with count > 0.

    ``normalized_expression`` and ``raw_counts`` are genes x cells. The threshold
    is a percentage (10 means 10%).
    """
    if not 0 <= expression_threshold <= 100:
        raise ValueError("expression_threshold must be between 0 and 100 percent")
    labels = np.asarray(cell_labels)
    if normalized_expression.ndim != 2 or normalized_expression.shape != (len(gene_ids), len(labels)):
        raise ValueError("Expression dimensions must be genes x cells and match IDs/labels")
    raw = normalized_expression if raw_counts is None else raw_counts
    if raw.shape != normalized_expression.shape:
        raise ValueError("raw_counts must have the same shape as normalized_expression")
    type_names = pd.unique(labels)
    rows: list[dict[str, object]] = []
    for cell_type in type_names:
        positions = np.flatnonzero(labels == cell_type)
        norm_block = normalized_expression[:, positions]
        raw_block = raw[:, positions]
        means = np.asarray(norm_block.mean(axis=1)).ravel()
        if sparse.issparse(raw_block):
            pct = np.asarray((raw_block > 0).sum(axis=1)).ravel() / len(positions) * 100.0
        else:
            pct = (np.asarray(raw_block) > 0).mean(axis=1) * 100.0
        rows.extend(
            {
                "cell_type": cell_type,
                "gene_id": gene,
                "mean_expression": float(mean),
                "percent_expressing": float(percent),
                "passes_expression_threshold": bool(percent >= expression_threshold),
            }
            for gene, mean, percent in zip(gene_ids, means, pct)
        )
    return pd.DataFrame(rows)


def prepare_expression_from_raw(
    expression_path: str | Path,
    metadata_path: str | Path,
    database: CellPhoneDBTables,
    output_dir: str | Path,
    *,
    sparse_cache_dir: str | Path,
    chunk_rows: int = 128,
    target_sum: float = 10_000.0,
    expression_threshold: float = 10.0,
    max_cells: int | None = None,
    max_genes: int | None = None,
    target_gene_ids: list[str] | None = None,
    random_seed: int = 42,
    profile: bool = False,
) -> ExpressionPreparation:
    """Prepare annotation-labelled expression in two cache passes, never densifying all genes.

    The raw TSV is converted to the Stage 2 sparse chunk cache once if absent. A
    first cache pass obtains full-library sizes; a second writes gene summaries
    and retains only expression rows mapped to CellPhoneDB v2 Ensembl IDs.
    """
    dataset_started = time.perf_counter()
    expression_path = Path(expression_path)
    metadata = load_metadata(metadata_path)
    cell_ids_all = expression_cell_ids(expression_path)
    alignment_started = time.perf_counter()
    alignment = validate_cell_alignment(metadata.index.astype(str), cell_ids_all, strict=True)
    labels_all = metadata.loc[cell_ids_all, "annotation"].astype(str).to_numpy()
    _timed(profile, "metadata alignment", alignment_started)
    _timed(profile, "dataset loading (metadata and expression header)", dataset_started)
    if max_cells is not None:
        if max_cells < 2:
            raise ValueError("max_cells must be at least 2")
        if max_cells < len(cell_ids_all):
            chosen = np.sort(np.random.default_rng(random_seed).choice(len(cell_ids_all), max_cells, replace=False))
        else:
            chosen = np.arange(len(cell_ids_all), dtype=np.int64)
    else:
        chosen = np.arange(len(cell_ids_all), dtype=np.int64)
    cell_ids = [cell_ids_all[i] for i in chosen]
    labels = labels_all[chosen]

    if max_genes is not None and max_genes < 1:
        raise ValueError("max_genes must be positive")
    if max_genes is not None and target_gene_ids is not None:
        raise ValueError("Use either max_genes or target_gene_ids, not both")
    if ((max_cells is not None and len(chosen) < len(cell_ids_all))
            or max_genes is not None or target_gene_ids is not None):
        return _prepare_selected_cells(
            expression_path, metadata, cell_ids_all, chosen, labels, database, Path(output_dir),
            Path(sparse_cache_dir), chunk_rows=chunk_rows, target_sum=target_sum,
            expression_threshold=expression_threshold, random_seed=random_seed,
            max_genes=max_genes, target_gene_ids=target_gene_ids, profile=profile,
        )

    cache = Path(sparse_cache_dir)
    cache_started = time.perf_counter()
    cache_valid = False
    manifest_path = cache / "manifest.json"
    if manifest_path.is_file():
        try:
            candidate = load_sparse_manifest(cache)
            cache_valid = (Path(candidate.get("source", "")).resolve() == expression_path.resolve()
                           and len(candidate.get("genes", [])) == candidate.get("n_genes")
                           and bool(candidate.get("chunks"))
                           and all((cache / name).is_file() for name in candidate["chunks"]))
            if cache_valid:
                first = sparse.load_npz(cache / candidate["chunks"][0])
                cache_valid = first.shape[1] == len(cell_ids_all)
        except (OSError, ValueError, KeyError, json.JSONDecodeError):
            cache_valid = False
    if not cache_valid:
        free_bytes, required_bytes = _require_cache_space(cache, expression_path,
                                                          len(cell_ids_all), len(cell_ids_all))
        if profile:
            print(f"[profile] cache capacity: {free_bytes / 1024**3:.2f} GiB free; "
                  f"estimated requirement {required_bytes / 1024**3:.2f} GiB", flush=True)
        quarantined = _quarantine_incomplete_cache(cache, expected_source=expression_path)
        if profile and quarantined:
            print(f"[profile] quarantined incomplete cache(s): {', '.join(quarantined)}", flush=True)
        write_sparse_cache(expression_path, cache, chunk_rows=chunk_rows)
    elif profile:
        print("[profile] sparse-cache mode: reused complete full cache", flush=True)
    cache_manifest = load_sparse_manifest(cache)
    if not cache_manifest.get("chunks"):
        raise ValueError("Sparse expression cache is empty")
    if len(cache_manifest.get("genes", [])) != cache_manifest.get("n_genes"):
        raise ValueError("Sparse cache gene manifest is inconsistent")
    _timed(profile, "sparse-cache loading/building", cache_started)

    library_sizes = np.zeros(len(chosen), dtype=np.float64)
    cache_cells: int | None = None
    for chunk in iter_sparse_cache(cache):
        if cache_cells is None:
            cache_cells = chunk.counts.shape[1]
        if chunk.counts.shape[1] != cache_cells:
            raise ValueError("Sparse cache chunks have inconsistent cell counts")
        if cache_cells != len(cell_ids_all):
            raise ValueError("Sparse cache does not align to the current expression header")
        selected = chunk.counts[:, chosen]
        library_sizes += np.asarray(selected.sum(axis=0)).ravel()

    destination = Path(output_dir)
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        raise FileExistsError(f"Refusing to overwrite nonempty analysis output directory: {destination}")
    summary_path = destination / "expression_summary.csv"
    mapped_expression_rows: list[sparse.csr_matrix] = []
    mapped_ensembl: list[str] = []
    mapping_status_counts = {"mapped": 0, "ambiguous": 0, "unmapped": 0}
    type_names = pd.unique(labels)
    first_summary_chunk = True

    for chunk in iter_sparse_cache(cache):
        raw = chunk.counts[:, chosen].tocsr()
        normalized = normalize_with_library_sizes(raw, library_sizes, target_sum=target_sum)
        expression_summary = summarize_cell_type_expression(
            normalized,
            list(chunk.genes),
            labels,
            raw_counts=raw,
            expression_threshold=expression_threshold,
        )
        expression_summary["mapping_status"] = "unmapped"
        expression_summary["ensembl_id"] = ""
        gene_map = map_dataset_identifiers(list(chunk.genes), database).set_index("expression_id")
        for gene_index, gene_id in enumerate(chunk.genes):
            status = gene_map.loc[gene_id, "mapping_status"]
            mapping_status_counts[status] += 1
            candidates = gene_map.loc[gene_id, "candidate_ensembl"]
            ensembl = candidates[0] if status == "mapped" and len(candidates) == 1 else ""
            if ensembl:
                mapped_expression_rows.append(normalized[gene_index, :])
                mapped_ensembl.append(ensembl)
                mask = expression_summary["gene_id"].eq(gene_id)
                expression_summary.loc[mask, "mapping_status"] = "mapped"
                expression_summary.loc[mask, "ensembl_id"] = ensembl
            elif status == "ambiguous":
                mask = expression_summary["gene_id"].eq(gene_id)
                expression_summary.loc[mask, "mapping_status"] = "ambiguous"
        expression_summary.to_csv(summary_path, index=False, mode="w" if first_summary_chunk else "a", header=first_summary_chunk)
        first_summary_chunk = False

    if not mapped_expression_rows:
        raise ValueError("No expression genes mapped to CellPhoneDB v2 Ensembl identifiers")
    gene_expression = sparse.vstack(mapped_expression_rows, format="csr")
    if len(set(mapped_ensembl)) != len(mapped_ensembl):
        raise ValueError("Multiple expression rows mapped to the same Ensembl ID; resolve duplicate rows before analysis")
    sparse.save_npz(destination / "database_gene_expression.npz", gene_expression, compressed=True)
    gene_ids_path = destination / "database_gene_ids.json"
    gene_ids_path.write_text(json.dumps(mapped_ensembl, indent=2), encoding="utf-8")
    database_ensembl = set(database.genes["ensembl"].astype(str))
    matched = database_ensembl.intersection(mapped_ensembl)
    coverage = {
        "database_version": "v2.0.0",
        "cell_type_column": "annotation",
        "expression_cells": len(cell_ids),
        "cell_types": len(type_names),
        "expression_gene_rows": int(sum(mapping_status_counts.values())),
        "mapped_expression_gene_rows": len(mapped_ensembl),
        "database_unique_ensembl_ids": len(database_ensembl),
        "database_ensembl_ids_found": len(matched),
        "database_gene_coverage_fraction": len(matched) / max(1, len(database_ensembl)),
        "expression_mapping_status_counts": mapping_status_counts,
        "expression_threshold_percent": expression_threshold,
        "normalization": "per-cell full-library CPM-like scaling to target_sum followed by log1p",
        "target_sum": target_sum,
        "random_seed": random_seed,
        "max_cells": max_cells,
        "strict_barcode_alignment": bool(alignment["matched_cells"] == len(cell_ids_all)),
    }
    (destination / "expression_coverage.json").write_text(json.dumps(coverage, indent=2), encoding="utf-8")
    (destination / "cell_ids.json").write_text(json.dumps(cell_ids, indent=2), encoding="utf-8")
    return ExpressionPreparation(
        gene_expression=gene_expression,
        gene_ids=tuple(mapped_ensembl),
        cell_labels=labels,
        cell_ids=tuple(cell_ids),
        coverage=coverage,
    )
