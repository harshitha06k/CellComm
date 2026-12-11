import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from src.ligand_receptor.bounded_analysis import (
    AnalysisPaused,
    _permutation_score_vector,
    run_interaction_analysis_bounded,
)
from src.ligand_receptor.database_loader import load_cellphonedb_database
from src.ligand_receptor.expression_analysis import ExpressionPreparation
from src.ligand_receptor.interaction_scoring import (
    _complex_stat,
    _protein_expression,
    interaction_expression_score,
    run_interaction_analysis,
)


ROOT = Path(__file__).resolve().parents[1]
DB_DIR = ROOT / "Data" / "database" / "cellphonedb_v2"


@pytest.fixture
def workdir():
    path = ROOT / "tests" / "bounded_tmp_probe"
    path.mkdir(exist_ok=True)
    for child_name in ("first", "second", "resumable", "output_resumable", "complex"):
        child = path / child_name
        child.mkdir(exist_ok=True)
        for artifact in child.iterdir():
            if artifact.is_file():
                artifact.unlink()
    for artifact in path.glob("*.csv"):
        artifact.unlink()
    try:
        yield path
    finally:
        for child_name in ("first", "second", "resumable", "output_resumable", "complex"):
            child = path / child_name
            for artifact in child.iterdir():
                if artifact.is_file():
                    artifact.unlink()
        for artifact in path.glob("*.csv"):
            artifact.unlink()


@pytest.fixture(scope="module")
def synthetic_analysis_inputs():
    db = load_cellphonedb_database(DB_DIR, strict_complexes=True)
    direct = db.sqlite_interactions.loc[
        ~db.sqlite_interactions.partner_a_is_complex.astype(bool)
        & ~db.sqlite_interactions.partner_b_is_complex.astype(bool)
    ]
    direct = direct.loc[
        direct.partner_a_receptor.astype(bool) != direct.partner_b_receptor.astype(bool)
    ]
    row = direct.iloc[0]
    ids = [str(row.id_cp_interaction)]
    proteins = [str(row.partner_a), str(row.partner_b)]
    ensembl = []
    for protein in dict.fromkeys(proteins):
        matches = db.genes.loc[db.genes.uniprot.astype(str).eq(protein), "ensembl"].dropna().astype(str)
        assert len(matches)
        ensembl.append(matches.iloc[0])
    cells = tuple(f"cell_{i}" for i in range(8))
    labels = np.array(["A", "A", "B", "B", "C", "C", "A", "B"], dtype=object)
    matrix = sparse.csr_matrix(np.array([
        [2, 0, 4, 0, 0, 3, 1, 0],
        [0, 2, 0, 4, 3, 0, 0, 1],
    ], dtype=np.float32))
    # Each interaction partner maps to one of the two rows. Keep unique IDs in prep.
    prep = ExpressionPreparation(matrix, tuple(ensembl), labels, cells, {})
    return prep, db, ids


def _run_bounded(prep, db, ids, output, **overrides):
    options = {"output_dir": output, "database_file": DB_DIR / "cellphone.db",
               "expression_threshold": 0.0, "permutations": 7, "random_seed": 31,
               "interaction_ids": ids, "batch_size": 7, "checkpoint_interval": 2}
    options.update(overrides)
    return run_interaction_analysis_bounded(prep, db, **options)


def test_bounded_output_matches_reference_numerically_and_reproducibly(
    workdir, synthetic_analysis_inputs
):
    prep, db, ids = synthetic_analysis_inputs
    reference = run_interaction_analysis(
        prep, db, expression_threshold=0.0, permutations=7, random_seed=31,
        interaction_ids=ids,
    )
    first = _run_bounded(prep, db, ids, workdir / "first")
    second = _run_bounded(prep, db, ids, workdir / "second")

    # Compare each vectorized null statistic to the reference row-by-row calculation.
    labels = np.asarray(prep.cell_labels, dtype=object)
    _, _, _, protein_base = _protein_expression(prep, db, labels, 0.0)
    types = list(dict.fromkeys(labels.tolist()))
    tested = reference.scores.loc[reference.scores.empirical_p_value.notna()].reset_index(drop=True)
    complex_keys = {}
    ligand_codes, receptor_codes, sender_codes, receiver_codes = [], [], [], []
    for row in tested.itertuples(index=False):
        lig = tuple(filter(None, row.ligand_subunits.split(";")))
        rec = tuple(filter(None, row.receptor_subunits.split(";")))
        for key in (lig, rec):
            if key not in complex_keys:
                complex_keys[key] = len(complex_keys)
        ligand_codes.append(complex_keys[lig]); receptor_codes.append(complex_keys[rec])
        sender_codes.append(types.index(row.sender_cell_type)); receiver_codes.append(types.index(row.receiver_cell_type))
    code_to_complex = {str(code): key for key, code in complex_keys.items()}
    rng = np.random.default_rng(31)
    for _ in range(7):
        permuted = rng.permutation(labels)
        p_means, p_pcts, _, _ = _protein_expression(prep, db, permuted, 0.0, protein_base)
        expected_null = []
        for row in tested.itertuples(index=False):
            lig, _, _ = _complex_stat(tuple(filter(None, row.ligand_subunits.split(";"))), p_means, p_pcts, 0.0)
            rec, _, _ = _complex_stat(tuple(filter(None, row.receptor_subunits.split(";"))), p_means, p_pcts, 0.0)
            expected_null.append(interaction_expression_score(
                lig[types.index(row.sender_cell_type)], rec[types.index(row.receiver_cell_type)]))
        actual_null = _permutation_score_vector(
            prep, db, permuted, 0.0, protein_base, code_to_complex,
            np.asarray(ligand_codes, dtype=np.int32), np.asarray(receptor_codes, dtype=np.int32),
            np.asarray(sender_codes, dtype=np.int16), np.asarray(receiver_codes, dtype=np.int16))
        np.testing.assert_array_equal(actual_null, np.asarray(expected_null))

    expected = workdir / "reference.csv"
    reference.scores.to_csv(expected, index=False)
    assert first.scores_path.read_bytes() == expected.read_bytes()
    assert second.scores_path.read_bytes() == expected.read_bytes()
    streamed = pd.read_csv(first.scores_path)
    serialized_reference = pd.read_csv(expected)
    assert list(streamed.columns) == list(reference.scores.columns)
    np.testing.assert_array_equal(streamed.interaction_expression_score.to_numpy(),
                                  serialized_reference.interaction_expression_score.to_numpy())
    np.testing.assert_array_equal(streamed.empirical_p_value.to_numpy(),
                                  serialized_reference.empirical_p_value.to_numpy())
    np.testing.assert_array_equal(streamed.adjusted_p_value.to_numpy(),
                                  serialized_reference.adjusted_p_value.to_numpy())
    assert first.summary["result_rows"] == len(reference.scores)
    assert not (workdir / "first" / ".analysis_stage.sqlite").exists()


def test_checkpoint_resume_and_incompatible_configuration_rejection(
    workdir, synthetic_analysis_inputs
):
    prep, db, ids = synthetic_analysis_inputs
    output = workdir / "resumable"
    with pytest.raises(AnalysisPaused, match="checkpointing permutation 3"):
        _run_bounded(prep, db, ids, output, stop_after_permutations=3)
    checkpoint = json.loads((output / "analysis_checkpoint.json").read_text(encoding="utf-8"))
    assert checkpoint["completed_permutations"] == 3
    assert checkpoint["config"]["random_seed"] == 31
    assert checkpoint["database_version"] == "v2.0.0"
    assert checkpoint["database_checksum_sha256"]
    assert checkpoint["input_cache_identity_sha256"]
    assert checkpoint["output_progress"]["staged_rows"] == checkpoint["staged_rows"]
    assert (output / checkpoint["null_counts_file"]).is_file()

    with pytest.raises(ValueError, match="Checkpoint is incompatible"):
        _run_bounded(prep, db, ids, output, random_seed=32)

    resumed = _run_bounded(prep, db, ids, output)
    reference = run_interaction_analysis(
        prep, db, expression_threshold=0.0, permutations=7, random_seed=31,
        interaction_ids=ids,
    )
    expected = workdir / "resumed_reference.csv"
    reference.scores.to_csv(expected, index=False)
    assert resumed.scores_path.read_bytes() == expected.read_bytes()
    final_state = json.loads((output / "analysis_checkpoint.json").read_text(encoding="utf-8"))
    assert final_state["stage"] == "complete"
    assert final_state["output_progress"]["rows_written"] == len(reference.scores)


def test_incremental_csv_export_recovers_without_duplicate_rows(workdir, synthetic_analysis_inputs):
    prep, db, ids = synthetic_analysis_inputs
    output = workdir / "output_resumable"
    with pytest.raises(AnalysisPaused, match="output batch 1"):
        _run_bounded(prep, db, ids, output, stop_after_output_batches=1)
    checkpoint = json.loads((output / "analysis_checkpoint.json").read_text(encoding="utf-8"))
    assert checkpoint["stage"] == "exporting"
    assert checkpoint["output_progress"]["rows_written"] == 7
    partial = output / "interaction_scores.csv.partial"
    assert partial.is_file()
    # Model a crash after writing data beyond the last committed checkpoint offset.
    with partial.open("ab") as handle:
        handle.write(b"uncommitted-tail\n")

    resumed = _run_bounded(prep, db, ids, output)
    reference = run_interaction_analysis(
        prep, db, expression_threshold=0.0, permutations=7, random_seed=31,
        interaction_ids=ids,
    )
    expected = workdir / "output_reference.csv"
    reference.scores.to_csv(expected, index=False)
    assert resumed.scores_path.read_bytes() == expected.read_bytes()
    assert len(pd.read_csv(resumed.scores_path)) == len(reference.scores)


def test_bounded_complex_interaction_matches_reference(workdir):
    db = load_cellphonedb_database(DB_DIR, strict_complexes=True)
    candidates = db.sqlite_interactions.loc[
        db.sqlite_interactions.partner_a_is_complex.astype(bool)
        | db.sqlite_interactions.partner_b_is_complex.astype(bool)
    ]
    candidates = candidates.loc[
        candidates.partner_a_receptor.astype(bool) != candidates.partner_b_receptor.astype(bool)
    ]
    row = candidates.iloc[0]
    proteins = []
    for key, is_complex in ((row.partner_a, row.partner_a_is_complex),
                            (row.partner_b, row.partner_b_is_complex)):
        if bool(is_complex):
            match = db.complexes.loc[db.complexes.complex_name.astype(str).eq(str(key))].iloc[0]
            proteins.extend(match.subunit_uniprot)
        else:
            proteins.append(str(key))
    genes = []
    for protein in proteins:
        matched = db.genes.loc[db.genes.uniprot.astype(str).eq(str(protein)), "ensembl"].dropna().astype(str)
        assert len(matched)
        genes.append(matched.iloc[0])
    gene_ids = tuple(dict.fromkeys(genes))
    values = np.vstack([np.array([1, 0, 2, 0, 3, 0, 1, 0], dtype=np.float32) * (i + 1)
                        for i in range(len(gene_ids))])
    labels = np.array(["A", "A", "B", "B", "C", "C", "A", "B"], dtype=object)
    prep = ExpressionPreparation(sparse.csr_matrix(values), gene_ids, labels,
                                 tuple(f"complex-cell-{i}" for i in range(8)), {})
    ids = [str(row.id_cp_interaction)]
    reference = run_interaction_analysis(prep, db, expression_threshold=0.0,
                                         permutations=5, random_seed=13, interaction_ids=ids)
    bounded = _run_bounded(prep, db, ids, workdir / "complex", expression_threshold=0.0,
                           permutations=5, random_seed=13)
    expected = workdir / "complex-reference.csv"
    reference.scores.to_csv(expected, index=False)
    assert bounded.scores_path.read_bytes() == expected.read_bytes()
