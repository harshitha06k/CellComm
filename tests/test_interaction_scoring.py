import numpy as np
import pandas as pd
from scipy import sparse

from src.ligand_receptor.expression_analysis import ExpressionPreparation, summarize_cell_type_expression
from src.ligand_receptor.interaction_scoring import (
    _complex_stat, benjamini_hochberg, empirical_p_value,
    interaction_expression_score, passes_expression_threshold, run_interaction_analysis,
)
from src.ligand_receptor.database_loader import load_cellphonedb_database


def test_complex_expression_uses_minimum_and_missing_is_unavailable():
    means = {"A": np.array([4.0, 7.0]), "B": np.array([2.0, 9.0])}
    pcts = {"A": np.array([50.0, 80.0]), "B": np.array([30.0, 90.0])}
    value, pct, available = _complex_stat(("A", "B"), means, pcts, 10)
    assert available
    np.testing.assert_allclose(value, [2, 7])
    np.testing.assert_allclose(pct, [30, 80])
    _, _, available = _complex_stat(("A", "MISSING"), means, pcts, 10)
    assert not available


def test_threshold_is_inclusive_and_score_is_arithmetic_mean():
    assert passes_expression_threshold(10.0, 10.0)
    assert not passes_expression_threshold(9.99, 10.0)
    assert interaction_expression_score(2, 6) == 4


def test_cell_type_mean_and_expressing_percentage():
    values = sparse.csr_matrix(np.array([[1.0, 3.0, 0.0, 0.0], [0.0, 0.0, 2.0, 4.0]]))
    summary = summarize_cell_type_expression(values, ("g1", "g2"), np.array(["A", "A", "B", "B"]),
                                             raw_counts=values, expression_threshold=50)
    a = summary.loc[summary.cell_type.eq("A")].set_index("gene_id")
    assert a.loc["g1", "mean_expression"] == 2.0
    assert a.loc["g1", "percent_expressing"] == 100.0
    assert bool(a.loc["g1", "passes_expression_threshold"])


def test_empirical_pvalue_and_bh_known_values():
    assert empirical_p_value(3.0, np.array([1.0, 3.0, 4.0])) == 0.75
    np.testing.assert_allclose(benjamini_hochberg(np.array([0.01, 0.04, 0.03])), [0.03, 0.04, 0.04])


def test_small_run_is_reproducible_and_does_not_create_false_tests():
    db = load_cellphonedb_database("Data/database/cellphonedb_v2")
    # Empty mapped-gene set is a valid edge-case fixture: all curated interactions
    # stay explicitly unavailable, never interpreted as biological negatives.
    prep = ExpressionPreparation(sparse.csr_matrix((0, 4), dtype=np.float32), (),
                                 np.array(["A", "A", "B", "B"], dtype=object),
                                 ("c1", "c2", "c3", "c4"), {})
    first = run_interaction_analysis(prep, db, permutations=3, random_seed=19)
    second = run_interaction_analysis(prep, db, permutations=3, random_seed=19)
    pd.testing.assert_frame_equal(first.scores, second.scores)
    assert first.summary["permutations"] == 3
    assert first.summary["interactions_passing_expression_threshold"] == 0
    assert first.scores.status.eq("unavailable_or_ambiguous").all()


def test_permutation_results_reproducible_on_actual_v2_interaction():
    db = load_cellphonedb_database("Data/database/cellphonedb_v2")
    row = db.sqlite_interactions.iloc[0]
    assert bool(row.partner_a_receptor) != bool(row.partner_b_receptor)
    ligand, receptor = (str(row.partner_b), str(row.partner_a)) if row.partner_a_receptor else (str(row.partner_a), str(row.partner_b))
    ens = {}
    for protein in (ligand, receptor):
        candidates = db.genes.loc[db.genes.uniprot.astype(str).eq(protein), "ensembl"].dropna().astype(str).unique()
        assert len(candidates)
        ens[protein] = candidates[0]
    ids = (ens[ligand], ens[receptor])
    matrix = sparse.csr_matrix(np.array([[5, 5, 0, 0], [0, 0, 5, 5]], dtype=np.float32))
    prep = ExpressionPreparation(matrix, ids, np.array(["sender", "sender", "receiver", "receiver"], dtype=object),
                                 ("c1", "c2", "c3", "c4"), {})
    one = run_interaction_analysis(prep, db, permutations=5, random_seed=7,
                                   interaction_ids=[str(row.id_cp_interaction)])
    two = run_interaction_analysis(prep, db, permutations=5, random_seed=7,
                                   interaction_ids=[str(row.id_cp_interaction)])
    pd.testing.assert_frame_equal(one.scores, two.scores)
    selected = one.scores.loc[one.scores.database_interaction_id.eq(row.id_cp_interaction)]
    assert selected.status.isin(["not_significant", "significant"]).any()
    assert one.summary["interactions"] == 1
    assert selected.empirical_p_value.dropna().between(1 / 6, 1).all()


