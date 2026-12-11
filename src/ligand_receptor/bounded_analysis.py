"""Bounded-memory CellPhoneDB-inspired analysis with resumable permutations.

The reference implementation remains in :mod:`interaction_scoring`. This
module preserves its formulas while moving result rows to SQLite and exporting
CSV in batches. Permutation checkpoints are atomic and input/config pinned.
"""
from __future__ import annotations

import hashlib
import json
import os
import sqlite3
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .database_loader import CellPhoneDBTables
from .expression_analysis import ExpressionPreparation
from .interaction_scoring import (
    _complex_stat,
    _protein_expression,
    benjamini_hochberg,
    interaction_expression_score,
    passes_expression_threshold,
)

RESULT_COLUMNS = [
    "sender_cell_type", "receiver_cell_type", "ligand", "receptor",
    "ligand_subunits", "receptor_subunits", "ligand_genes", "receptor_genes",
    "ligand_expression", "receptor_expression", "ligand_percent_expressing",
    "receptor_percent_expressing", "interaction_expression_score",
    "empirical_p_value", "adjusted_p_value", "database_interaction_id", "status",
    "development_only_subset",
]
_SQL_TYPES = {
    "sender_cell_type": "TEXT", "receiver_cell_type": "TEXT", "ligand": "TEXT",
    "receptor": "TEXT", "ligand_subunits": "TEXT", "receptor_subunits": "TEXT",
    "ligand_genes": "TEXT", "receptor_genes": "TEXT", "ligand_expression": "REAL",
    "receptor_expression": "REAL", "ligand_percent_expressing": "REAL",
    "receptor_percent_expressing": "REAL", "interaction_expression_score": "REAL",
    "empirical_p_value": "REAL", "adjusted_p_value": "REAL",
    "database_interaction_id": "TEXT", "status": "TEXT", "development_only_subset": "INTEGER",
}


@dataclass(frozen=True)
class BoundedAnalysisResult:
    coverage: pd.DataFrame
    summary: dict[str, Any]
    scores_path: Path


class AnalysisPaused(RuntimeError):
    """Raised by the explicit test/development pause hook after a safe checkpoint."""


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _array_hash(digest: Any, values: np.ndarray) -> None:
    arr = np.ascontiguousarray(values)
    digest.update(str(arr.dtype).encode())
    digest.update(str(arr.shape).encode())
    digest.update(memoryview(arr).cast("B"))


def _input_identity(prep: ExpressionPreparation) -> str:
    digest = hashlib.sha256()
    digest.update(json.dumps(list(prep.gene_ids), separators=(",", ":")).encode())
    digest.update(json.dumps(list(prep.cell_ids), separators=(",", ":")).encode())
    digest.update(json.dumps([str(x) for x in prep.cell_labels], separators=(",", ":")).encode())
    matrix = prep.gene_expression.tocsr(copy=False)
    _array_hash(digest, matrix.indptr)
    _array_hash(digest, matrix.indices)
    _array_hash(digest, matrix.data)
    return digest.hexdigest()


def _atomic_json(path: Path, value: dict[str, Any]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2), encoding="utf-8")
    os.replace(temporary, path)


def _save_checkpoint(path: Path, state: dict[str, Any], null_counts: np.ndarray | None,
                     old_counts: str | None) -> None:
    counts_name = None
    if null_counts is not None:
        counts_name = f"checkpoint_null_counts_{int(state['completed_permutations']):06d}.npy"
        temp_counts = path.parent / (counts_name + ".tmp")
        with temp_counts.open("wb") as handle:
            np.save(handle, null_counts, allow_pickle=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp_counts, path.parent / counts_name)
    state["null_counts_file"] = counts_name
    _atomic_json(path, state)
    if old_counts and old_counts != counts_name:
        (path.parent / old_counts).unlink(missing_ok=True)


def _create_stage_db(path: Path) -> sqlite3.Connection:
    connection = sqlite3.connect(path)
    columns = ", ".join(f'"{name}" {_SQL_TYPES[name]}' for name in RESULT_COLUMNS)
    connection.execute(f"CREATE TABLE scores (row_id INTEGER PRIMARY KEY, {columns})")
    return connection


def _complex_components(key: str, is_complex: bool, db: CellPhoneDBTables) -> tuple[str, ...]:
    if is_complex:
        row = db.complexes.loc[db.complexes.complex_name.astype(str).eq(str(key))]
        return tuple(row.iloc[0].subunit_uniprot) if len(row) else ()
    return (str(key),)


def _make_fingerprint(prep: ExpressionPreparation, db: CellPhoneDBTables, db_file: Path,
                      config: dict[str, Any]) -> dict[str, Any]:
    checksum = _file_sha256(db_file)
    identity = _input_identity(prep)
    canonical = json.dumps(config, sort_keys=True, separators=(",", ":"))
    fingerprint = hashlib.sha256((canonical + db.validation.get("database_version", "v2.0.0")
                                  + checksum + identity).encode()).hexdigest()
    return {"fingerprint": fingerprint, "config": config,
            "database_version": "v2.0.0", "database_checksum_sha256": checksum,
            "input_cache_identity_sha256": identity}


def _initialize_result_rows(connection: sqlite3.Connection, prep: ExpressionPreparation,
                            db: CellPhoneDBTables, threshold: float,
                            interaction_ids: list[str] | tuple[str, ...] | None,
                            max_interactions: int | None, batch_size: int
                            ) -> tuple[pd.DataFrame, int, Any]:
    labels = np.asarray(prep.cell_labels, dtype=object)
    types = list(dict.fromkeys(labels.tolist()))
    means, pcts, protein_genes, protein_base = _protein_expression(prep, db, labels, threshold)
    interactions = db.sqlite_interactions
    if interaction_ids is not None:
        ids = [str(v).strip() for v in interaction_ids]
        if not ids or any(not v for v in ids) or len(set(ids)) != len(ids):
            raise ValueError("interaction_ids must be nonempty, unique identifiers")
        known = set(interactions.id_cp_interaction.astype(str))
        missing = [v for v in ids if v not in known]
        if missing:
            raise ValueError(f"Requested interaction IDs are absent from CellPhoneDB v2.0.0: {missing[:10]}")
        interactions = interactions.set_index("id_cp_interaction").loc[ids].reset_index()
    elif max_interactions is not None:
        if max_interactions < 1:
            raise ValueError("max_interactions must be positive")
        interactions = interactions.head(max_interactions).copy()

    placeholders = ",".join("?" for _ in range(len(RESULT_COLUMNS) + 1))
    insert = f"INSERT INTO scores (row_id,{','.join(chr(34)+c+chr(34) for c in RESULT_COLUMNS)}) VALUES ({placeholders})"
    rows: list[tuple[Any, ...]] = []
    coverage_rows: list[dict[str, Any]] = []
    row_id = 0
    development = bool(max_interactions is not None or prep.coverage.get("max_genes") is not None
                       or prep.coverage.get("max_cells") is not None)
    for item in interactions.itertuples(index=False):
        iid = str(item.id_cp_interaction)
        a, b = str(item.partner_a), str(item.partner_b)
        ac = _complex_components(a, bool(item.partner_a_is_complex), db)
        bc = _complex_components(b, bool(item.partner_b_is_complex), db)
        direction_ok = bool(item.partner_a_receptor) != bool(item.partner_b_receptor)
        if item.partner_a_receptor:
            ligand_key, receptor_key, lig_components, rec_components = b, a, bc, ac
        elif item.partner_b_receptor:
            ligand_key, receptor_key, lig_components, rec_components = a, b, ac, bc
        else:
            ligand_key, receptor_key, lig_components, rec_components = a, b, ac, bc
        lig_mean, lig_pct, lig_ok = _complex_stat(lig_components, means, pcts, threshold)
        rec_mean, rec_pct, rec_ok = _complex_stat(rec_components, means, pcts, threshold)
        available = lig_ok and rec_ok and direction_ok
        coverage_rows.append({
            "interaction_id": iid,
            "both_partners_mapped": bool(ac and bc and all(x in means for x in ac + bc)),
            "all_required_subunits_available": bool(lig_ok and rec_ok),
            "direction_resolvable": direction_ok,
            "passes_expression_threshold": False,
            "development_only_subset": development,
        })
        lig_gene_text = ";".join(g for protein in lig_components for g in protein_genes.get(protein, ()))
        rec_gene_text = ";".join(g for protein in rec_components for g in protein_genes.get(protein, ()))
        for sender, sender_name in enumerate(types):
            for receiver, receiver_name in enumerate(types):
                lm = float(lig_mean[sender]) if available else None
                rm = float(rec_mean[receiver]) if available else None
                lp = float(lig_pct[sender]) if available else None
                rp = float(rec_pct[receiver]) if available else None
                passes = bool(available and passes_expression_threshold(lp, threshold)
                              and passes_expression_threshold(rp, threshold))
                status = "tested" if passes else ("below_expression_threshold" if available
                                                   else "unavailable_or_ambiguous")
                score = interaction_expression_score(lm, rm) if available else None
                rows.append((row_id, sender_name, receiver_name, ligand_key, receptor_key,
                             ";".join(lig_components), ";".join(rec_components), lig_gene_text,
                             rec_gene_text, lm, rm, lp, rp, score, None, None, iid, status,
                             int(development)))
                if passes:
                    coverage_rows[-1]["passes_expression_threshold"] = True
                row_id += 1
                if len(rows) >= batch_size:
                    connection.executemany(insert, rows)
                    rows.clear()
    if rows:
        connection.executemany(insert, rows)
    connection.commit()
    return pd.DataFrame(coverage_rows), row_id, protein_base


def _tested_arrays(connection: sqlite3.Connection, db: CellPhoneDBTables,
                   types: list[str]) -> tuple[dict[str, tuple[str, ...]], np.ndarray,
                                             np.ndarray, np.ndarray, np.ndarray, np.ndarray,
                                             np.ndarray]:
    count = connection.execute("SELECT COUNT(*) FROM scores WHERE status='tested'").fetchone()[0]
    row_ids = np.empty(count, dtype=np.int64)
    ligand_codes = np.empty(count, dtype=np.int32)
    receptor_codes = np.empty(count, dtype=np.int32)
    sender_codes = np.empty(count, dtype=np.int16)
    receiver_codes = np.empty(count, dtype=np.int16)
    observed = np.empty(count, dtype=np.float64)
    complex_codes: dict[tuple[str, ...], int] = {}
    complex_keys: dict[str, tuple[str, ...]] = {}
    type_index = {value: i for i, value in enumerate(types)}
    cursor = connection.execute(
        "SELECT row_id,ligand_subunits,receptor_subunits,sender_cell_type,receiver_cell_type,"
        "interaction_expression_score FROM scores WHERE status='tested' ORDER BY row_id")
    for index, (rowid, lig_text, rec_text, sender, receiver, score) in enumerate(cursor):
        lig = tuple(filter(None, str(lig_text).split(";")))
        rec = tuple(filter(None, str(rec_text).split(";")))
        for key in (lig, rec):
            if key not in complex_codes:
                code = len(complex_codes)
                complex_codes[key] = code
                complex_keys[str(code)] = key
        row_ids[index] = rowid
        ligand_codes[index] = complex_codes[lig]
        receptor_codes[index] = complex_codes[rec]
        sender_codes[index] = type_index[sender]
        receiver_codes[index] = type_index[receiver]
        observed[index] = score
    return complex_keys, row_ids, ligand_codes, receptor_codes, sender_codes, receiver_codes, observed


def _permutation_score_vector(prep: ExpressionPreparation, db: CellPhoneDBTables,
                              permuted_labels: np.ndarray, threshold: float, base: Any,
                              complex_keys: dict[str, tuple[str, ...]],
                              ligand_codes: np.ndarray, receptor_codes: np.ndarray,
                              sender_codes: np.ndarray, receiver_codes: np.ndarray) -> np.ndarray:
    """Vectorize the same partner-mean arithmetic, memoizing each complex once."""
    means, pcts, _, _ = _protein_expression(prep, db, permuted_labels, threshold, base)
    by_code: list[np.ndarray | None] = [None] * len(complex_keys)
    for code_text, components in complex_keys.items():
        values, _, available = _complex_stat(components, means, pcts, threshold)
        if not available:
            raise ValueError("A tested interaction became unavailable during a permutation")
        by_code[int(code_text)] = values
    complex_means = np.vstack(by_code) if by_code else np.empty((0, 0))
    return (complex_means[ligand_codes, sender_codes]
            + complex_means[receptor_codes, receiver_codes]) / 2.0


def _save_final_scores(connection: sqlite3.Connection, pvals: np.ndarray, qvals: np.ndarray,
                       row_ids: np.ndarray, batch_size: int, fdr_alpha: float) -> None:
    updates = []
    for row_id, pvalue, qvalue in zip(row_ids, pvals, qvals):
        status = "significant" if qvalue <= fdr_alpha else "not_significant"
        updates.append((float(pvalue), float(qvalue), status, int(row_id)))
        if len(updates) >= batch_size:
            connection.executemany("UPDATE scores SET empirical_p_value=?,adjusted_p_value=?,status=? WHERE row_id=?", updates)
            updates.clear()
    if updates:
        connection.executemany("UPDATE scores SET empirical_p_value=?,adjusted_p_value=?,status=? WHERE row_id=?", updates)
    connection.commit()


def _export_scores(connection: sqlite3.Connection, output_path: Path, checkpoint: Path,
                   state: dict[str, Any], batch_size: int,
                   stop_after_batches: int | None = None) -> None:
    partial = output_path.with_suffix(output_path.suffix + ".partial")
    expected_rows = int(state["staged_rows"])
    offset = int(state.get("output_byte_offset", 0))
    completed_rows = int(state.get("output_rows", 0))
    if completed_rows < 0 or completed_rows > expected_rows:
        raise ValueError("Checkpoint output row count is invalid")
    if not partial.exists() and output_path.exists() and completed_rows == expected_rows:
        # Crash after atomic rename but before marking checkpoint complete.
        with output_path.open("rb") as handle:
            actual_rows = sum(chunk.count(b"\n") for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b"")) - 1
        if actual_rows != expected_rows:
            raise ValueError("Final score CSV row count does not match checkpoint")
        return
    if not partial.exists() and offset:
        raise ValueError("Checkpoint expects partial score CSV, but it is missing")
    if partial.exists() and partial.stat().st_size < offset:
        raise ValueError("Partial score CSV is shorter than its committed checkpoint offset")
    mode = "r+b" if partial.exists() else "w+b"
    with partial.open(mode) as binary:
        if offset:
            binary.truncate(offset)
            binary.seek(offset)
        else:
            binary.seek(0)
            binary.truncate()
            text = os.fdopen(os.dup(binary.fileno()), "w", encoding="utf-8", newline="")
            pd.DataFrame(columns=RESULT_COLUMNS).to_csv(text, index=False)
            text.flush()
            os.fsync(text.fileno())
            text.close()
            binary.seek(0, os.SEEK_END)
            offset = binary.tell()
        text = os.fdopen(os.dup(binary.fileno()), "w", encoding="utf-8", newline="")
        cursor = connection.execute(
            f"SELECT {','.join(chr(34)+c+chr(34) for c in RESULT_COLUMNS)} FROM scores WHERE row_id>? ORDER BY row_id",
            (int(state.get("last_output_row_id", -1)),),
        )
        last_id = int(state.get("last_output_row_id", -1))
        batches_written = 0
        while True:
            batch = cursor.fetchmany(batch_size)
            if not batch:
                break
            frame = pd.DataFrame.from_records(batch, columns=RESULT_COLUMNS)
            if "development_only_subset" in frame:
                frame["development_only_subset"] = frame["development_only_subset"].astype(bool)
            frame.to_csv(text, index=False, header=False, na_rep="")
            last_id += len(batch)
            text.flush()
            os.fsync(text.fileno())
            binary.seek(0, os.SEEK_END)
            offset = binary.tell()
            state["output_byte_offset"] = offset
            state["output_rows"] = int(state.get("output_rows", 0)) + len(batch)
            state["last_output_row_id"] = last_id
            state["output_progress"] = {"rows_written": state["output_rows"], "byte_offset": offset}
            _atomic_json(checkpoint, state)
            batches_written += 1
            if batches_written == stop_after_batches:
                text.close()
                raise AnalysisPaused(f"Paused after checkpointing output batch {batches_written}")
        text.close()
    if int(state.get("output_rows", 0)) != expected_rows:
        raise ValueError("Incremental CSV export row count does not match staged result count")
    os.replace(partial, output_path)


def _export_significant(connection: sqlite3.Connection, path: Path, batch_size: int) -> int:
    partial = path.with_suffix(path.suffix + ".partial")
    partial.unlink(missing_ok=True)
    cursor = connection.execute(
        f"SELECT {','.join(chr(34)+c+chr(34) for c in RESULT_COLUMNS)} FROM scores WHERE status='significant' ORDER BY row_id")
    count = 0
    first = True
    with partial.open("w", encoding="utf-8", newline="") as handle:
        while True:
            batch = cursor.fetchmany(batch_size)
            if not batch:
                break
            frame = pd.DataFrame.from_records(batch, columns=RESULT_COLUMNS)
            frame["development_only_subset"] = frame["development_only_subset"].astype(bool)
            frame.to_csv(handle, index=False, header=first, na_rep="")
            first = False
            count += len(batch)
            handle.flush()
            os.fsync(handle.fileno())
        if first:
            pd.DataFrame(columns=RESULT_COLUMNS).to_csv(handle, index=False)
    os.replace(partial, path)
    return count


def run_interaction_analysis_bounded(
    prep: ExpressionPreparation,
    db: CellPhoneDBTables,
    *,
    output_dir: str | Path,
    database_file: str | Path,
    expression_threshold: float = 10.0,
    permutations: int = 1000,
    random_seed: int = 42,
    fdr_alpha: float = 0.05,
    max_interactions: int | None = None,
    interaction_ids: list[str] | tuple[str, ...] | None = None,
    batch_size: int = 10000,
    checkpoint_interval: int = 10,
    summary_metadata: dict[str, Any] | None = None,
    stop_after_permutations: int | None = None,
    stop_after_output_batches: int | None = None,
    profile: bool = False,
) -> BoundedAnalysisResult:
    """Run the existing method without retaining the complete score table.

    Scores are staged in a local SQLite file and exported to CSV in batches.
    Checkpoints occur every `checkpoint_interval` completed permutations.
    """
    if not 0 <= expression_threshold <= 100:
        raise ValueError("expression_threshold must be in [0, 100]")
    if permutations < 1 or batch_size < 1 or checkpoint_interval < 1:
        raise ValueError("permutations, batch_size, and checkpoint_interval must be positive")
    if stop_after_permutations is not None and not 1 <= stop_after_permutations < permutations:
        raise ValueError("stop_after_permutations must be between 1 and permutations-1")
    if stop_after_output_batches is not None and stop_after_output_batches < 1:
        raise ValueError("stop_after_output_batches must be positive")
    if not 0 < fdr_alpha < 1:
        raise ValueError("fdr_alpha must be in (0, 1)")
    if max_interactions is not None and interaction_ids is not None:
        raise ValueError("Use either max_interactions or interaction_ids, not both")
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    db_file = Path(database_file)
    checkpoint = out / "analysis_checkpoint.json"
    stage_db = out / ".analysis_stage.sqlite"
    scores_path = out / "interaction_scores.csv"
    config = {"expression_threshold": expression_threshold, "permutations": permutations,
              "random_seed": random_seed, "fdr_alpha": fdr_alpha,
              "max_interactions": max_interactions,
              "interaction_ids": list(interaction_ids) if interaction_ids is not None else None,
              "batch_size": batch_size, "checkpoint_interval": checkpoint_interval,
              "summary_metadata": summary_metadata or {}}
    identity = _make_fingerprint(prep, db, db_file, config)
    coverage: pd.DataFrame
    stage_started = time.perf_counter()
    output_started: float | None = None

    if checkpoint.exists():
        state = json.loads(checkpoint.read_text(encoding="utf-8"))
        for key, value in identity.items():
            if state.get(key) != value:
                raise ValueError(f"Checkpoint is incompatible: {key} differs")
        if not stage_db.is_file() and state.get("stage") != "complete":
            raise ValueError("Checkpoint staging database is missing; refusing to resume")
        if state.get("stage") not in {"permuting", "exporting", "complete"}:
            raise ValueError("Checkpoint has an unsupported analysis stage; refusing to resume")
        if not 0 <= int(state.get("completed_permutations", -1)) <= permutations:
            raise ValueError("Checkpoint permutation count is invalid; refusing to resume")
        connection = sqlite3.connect(stage_db) if stage_db.exists() else None
        if state.get("stage") == "complete":
            required_outputs = [scores_path, out / "significant_interactions.csv",
                                out / "interaction_coverage.csv", out / "analysis_summary.json"]
            missing_outputs = [str(path) for path in required_outputs if not path.is_file()]
            if missing_outputs:
                raise ValueError(f"Completed checkpoint output is missing files: {missing_outputs}")
            if scores_path.stat().st_size != int(state.get("output_progress", {}).get("byte_offset", -1)):
                raise ValueError("Completed score CSV size differs from checkpoint output progress")
            summary = json.loads((out / "analysis_summary.json").read_text(encoding="utf-8"))
            coverage = pd.read_csv(out / "interaction_coverage.csv")
            return BoundedAnalysisResult(coverage, summary, scores_path)
        assert connection is not None
        if connection.execute("PRAGMA quick_check").fetchone()[0] != "ok":
            connection.close()
            raise ValueError("Checkpoint staging database failed SQLite integrity check")
        if connection.execute("SELECT COUNT(*) FROM scores").fetchone()[0] != int(state["staged_rows"]):
            connection.close()
            raise ValueError("Checkpoint staging row count differs; refusing to resume")
        # Recompute the small coverage summary from the stable staged table.
        coverage = pd.read_sql_query(
            "SELECT database_interaction_id AS interaction_id, MAX(status!='unavailable_or_ambiguous') AS both_partners_mapped, "
            "MAX(status!='unavailable_or_ambiguous') AS all_required_subunits_available, "
            "MAX(status!='unavailable_or_ambiguous') AS direction_resolvable, "
            "MAX(status IN ('tested','significant','not_significant')) AS passes_expression_threshold, "
            "MAX(development_only_subset) AS development_only_subset FROM scores GROUP BY database_interaction_id", connection)
        # Flags must reflect the original coverage rows, retained in a sidecar.
        coverage_path = out / ".interaction_coverage.json"
        if not coverage_path.is_file():
            connection.close()
            raise ValueError("Checkpoint coverage sidecar is missing; refusing to resume")
        coverage = pd.DataFrame(json.loads(coverage_path.read_text(encoding="utf-8")))
        old_counts = state.get("null_counts_file")
        null_counts = np.load(out / old_counts, allow_pickle=False) if old_counts else np.zeros(0, dtype=np.int64)
        if state.get("stage") == "permuting":
            tested = _tested_arrays(connection, db, list(dict.fromkeys(np.asarray(prep.cell_labels, dtype=object).tolist())))
            complex_keys, tested_row_ids, lig_codes, rec_codes, sender_codes, receiver_codes, observed = tested
            if null_counts.shape != observed.shape:
                connection.close()
                raise ValueError("Checkpoint permutation count shape differs from tested rows")
            rng = np.random.default_rng()
            rng.bit_generator.state = state["rng_state"]
            labels = np.asarray(prep.cell_labels, dtype=object)
            _, _, _, base = _protein_expression(prep, db, labels, expression_threshold)
            perm_started = time.perf_counter()
            for perm_index in range(int(state["completed_permutations"]), permutations):
                permuted = rng.permutation(labels)
                perm_scores = _permutation_score_vector(prep, db, permuted, expression_threshold,
                                                        base, complex_keys, lig_codes, rec_codes,
                                                        sender_codes, receiver_codes)
                null_counts += perm_scores >= observed
                del permuted, perm_scores
                completed = perm_index + 1
                if (completed % checkpoint_interval == 0 or completed == permutations
                        or completed == stop_after_permutations):
                    previous = state.get("null_counts_file")
                    state.update({"stage": "permuting", "completed_permutations": completed,
                                  "rng_state": rng.bit_generator.state,
                                  "output_progress": {"staged_rows": state["staged_rows"], "csv_rows": 0}})
                    _save_checkpoint(checkpoint, state, null_counts, previous)
                    old_counts = state.get("null_counts_file")
                    if completed == stop_after_permutations and completed < permutations:
                        connection.close()
                        raise AnalysisPaused(f"Paused after checkpointing permutation {completed}")
            if profile:
                print(f"[profile] bounded permutations ({permutations}): {time.perf_counter()-perm_started:.3f}s", flush=True)
            pvals = (1 + null_counts) / (permutations + 1)
            del base, labels, complex_keys, lig_codes, rec_codes, sender_codes, receiver_codes, observed
            qvals = benjamini_hochberg(pvals)
            _save_final_scores(connection, pvals, qvals, tested_row_ids, batch_size, fdr_alpha)
            state.update({"stage": "exporting", "completed_permutations": permutations,
                          "output_byte_offset": 0, "output_rows": 0, "last_output_row_id": -1})
            _save_checkpoint(checkpoint, state, None, state.get("null_counts_file"))
        if state.get("stage") == "exporting":
            output_started = time.perf_counter()
            try:
                _export_scores(connection, scores_path, checkpoint, state, batch_size,
                               stop_after_output_batches)
            except Exception:
                connection.close()
                raise
    else:
        if stage_db.exists() or scores_path.exists() or (out / "interaction_scores.csv.partial").exists():
            raise ValueError("Partial analysis artifacts exist without a checkpoint; use a fresh output directory")
        connection = _create_stage_db(stage_db)
        coverage, staged_rows, base = _initialize_result_rows(
            connection, prep, db, expression_threshold, interaction_ids, max_interactions, batch_size)
        coverage_path = out / ".interaction_coverage.json"
        coverage_path.write_text(coverage.to_json(orient="records"), encoding="utf-8")
        types = list(dict.fromkeys(np.asarray(prep.cell_labels, dtype=object).tolist()))
        tested = _tested_arrays(connection, db, types)
        complex_keys, tested_row_ids, lig_codes, rec_codes, sender_codes, receiver_codes, observed = tested
        rng = np.random.default_rng(random_seed)
        null_counts = np.zeros(len(tested_row_ids), dtype=np.int64)
        state = {**identity, "stage": "permuting", "completed_permutations": 0,
                 "rng_state": rng.bit_generator.state, "staged_rows": staged_rows,
                 "output_progress": {"staged_rows": staged_rows, "csv_rows": 0}}
        _save_checkpoint(checkpoint, state, null_counts, None)
        labels = np.asarray(prep.cell_labels, dtype=object)
        perm_started = time.perf_counter()
        for perm_index in range(permutations):
            permuted = rng.permutation(labels)
            perm_scores = _permutation_score_vector(prep, db, permuted, expression_threshold,
                                                    base, complex_keys, lig_codes, rec_codes,
                                                    sender_codes, receiver_codes)
            null_counts += perm_scores >= observed
            del permuted, perm_scores
            completed = perm_index + 1
            if (completed % checkpoint_interval == 0 or completed == permutations
                    or completed == stop_after_permutations):
                previous = state.get("null_counts_file")
                state.update({"stage": "permuting", "completed_permutations": completed,
                              "rng_state": rng.bit_generator.state,
                              "output_progress": {"staged_rows": staged_rows, "csv_rows": 0}})
                _save_checkpoint(checkpoint, state, null_counts, previous)
                if completed == stop_after_permutations and completed < permutations:
                    connection.close()
                    raise AnalysisPaused(f"Paused after checkpointing permutation {completed}")
        if profile:
            print(f"[profile] bounded permutations ({permutations}): {time.perf_counter()-perm_started:.3f}s", flush=True)
        pvals = (1 + null_counts) / (permutations + 1)
        del base, labels, complex_keys, lig_codes, rec_codes, sender_codes, receiver_codes, observed
        qvals = benjamini_hochberg(pvals)
        _save_final_scores(connection, pvals, qvals, tested_row_ids, batch_size, fdr_alpha)
        state.update({"stage": "exporting", "completed_permutations": permutations,
                      "output_byte_offset": 0, "output_rows": 0, "last_output_row_id": -1})
        _save_checkpoint(checkpoint, state, None, state.get("null_counts_file"))
        output_started = time.perf_counter()
        try:
            _export_scores(connection, scores_path, checkpoint, state, batch_size,
                           stop_after_output_batches)
        except Exception:
            connection.close()
            raise

    # Materialize only the small coverage table; score rows remain on disk.
    if coverage.empty:
        coverage = pd.DataFrame(json.loads((out / ".interaction_coverage.json").read_text(encoding="utf-8")))
    significant_count = _export_significant(connection, out / "significant_interactions.csv", batch_size)
    coverage.to_csv(out / "interaction_coverage.csv", index=False)
    summary = {
        "database_version": "v2.0.0", "interactions": int(coverage.shape[0]),
        "both_partners_mapped": int(coverage.both_partners_mapped.sum()),
        "all_required_subunits_available": int(coverage.all_required_subunits_available.sum()),
        "interactions_passing_expression_threshold": int(coverage.passes_expression_threshold.sum()),
        "statistically_significant_interaction_cell_type_pairs": significant_count,
        "permutations": permutations, "random_seed": random_seed,
        "development_only_interaction_subset": max_interactions is not None or interaction_ids is not None,
        "interaction_limit": max_interactions,
        "selected_interaction_ids": list(interaction_ids) if interaction_ids is not None else None,
        "expression_threshold_percent": expression_threshold, "fdr_alpha": fdr_alpha,
        "score": "arithmetic mean of normalized ligand and receptor complex expression",
        "bounded_memory_output": True, "checkpoint_interval": checkpoint_interval,
        "result_rows": int(state["staged_rows"]),
    }
    summary.update(summary_metadata or {})
    (out / "analysis_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    # Mark completion atomically after outputs are durable.
    state.update({"stage": "complete", "output_progress": {"rows_written": int(state["staged_rows"]),
                                                              "byte_offset": scores_path.stat().st_size}})
    _save_checkpoint(checkpoint, state, None, state.get("null_counts_file"))
    connection.close()
    for name in out.glob("checkpoint_null_counts_*.npy"):
        name.unlink(missing_ok=True)
    if stage_db.exists():
        stage_db.unlink()
    (out / ".interaction_coverage.json").unlink(missing_ok=True)
    if profile and output_started is not None:
        print(f"[profile] output writing: {time.perf_counter()-output_started:.3f}s", flush=True)
    if profile:
        print(f"[profile] bounded analysis total: {time.perf_counter()-stage_started:.3f}s", flush=True)
    return BoundedAnalysisResult(coverage, summary, scores_path)
