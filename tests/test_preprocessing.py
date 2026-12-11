import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from src.preprocessing.data_loader import (
    expression_cell_ids,
    iter_expression_chunks,
    load_metadata,
    sparse_gene_statistics,
    validate_expression_metadata_alignment,
)
from src.preprocessing.config import load_preprocessing_config
from src.preprocessing.data_validation import validate_cell_alignment, validate_metadata
from src.preprocessing.normalization import TrainFittedGeneTransform, normalize_counts_cpm_log1p
from src.preprocessing.splitting import assert_disjoint_cells, split_cells


def metadata_frame(n=20):
    return pd.DataFrame(
        {
            "Fetus": [f"D{i % 5 + 6}" for i in range(n)],
            "location": ["Decidua", "Placenta"] * (n // 2),
            "final_cluster": np.arange(n) % 4,
            "annotation": [f"type{i % 2}" for i in range(n)],
        },
        index=[f"cell{i}" for i in range(n)],
    )


class ValidationTests(unittest.TestCase):
    def test_metadata_fields_are_preserved_and_required(self):
        meta = metadata_frame()
        validate_metadata(meta)
        self.assertListEqual(list(meta.columns), ["Fetus", "location", "final_cluster", "annotation"])
        with self.assertRaisesRegex(ValueError, "missing required"):
            validate_metadata(meta.drop(columns="annotation"))

    def test_config_paths_resolve_relative_to_project(self):
        project = Path(__file__).resolve().parent.parent
        config = load_preprocessing_config(project / "configs" / "preprocessing.toml")
        self.assertEqual(config["paths"]["metadata"], project / "Data" / "meta_10x.txt")
        self.assertEqual(config["paths"]["sparse_cache"], project / "Data" / "processed" / "expression_sparse")
        self.assertEqual(config["normalization"]["top_genes"], 200)

    def test_barcode_alignment_reorders_by_metadata_and_detects_missing(self):
        result = validate_cell_alignment(["a", "b"], ["b", "a"])
        np.testing.assert_array_equal(result["expression_positions"], [1, 0])
        with self.assertRaisesRegex(ValueError, "barcode mismatch"):
            validate_cell_alignment(["a", "b"], ["a", "c"])


class LoaderTests(unittest.TestCase):
    def test_small_tsv_alignment_and_chunked_sparse_read(self):
        fixtures = Path(__file__).parent / "fixtures"
        loaded_meta = load_metadata(fixtures / "metadata.tsv")
        self.assertEqual(expression_cell_ids(fixtures / "counts.tsv"), ["cell2", "cell0", "cell3", "cell1"])
        alignment = validate_expression_metadata_alignment(fixtures / "counts.tsv", loaded_meta)
        self.assertEqual(alignment["matched_cells"], 4)
        chunks = list(iter_expression_chunks(fixtures / "counts.tsv", chunk_rows=2))
        self.assertEqual([gene for chunk in chunks for gene in chunk.genes], ["g1", "g2", "g3"])
        matrix = sparse.vstack([chunk.counts for chunk in chunks], format="csr")
        means, variances = sparse_gene_statistics([matrix], np.arange(4))
        np.testing.assert_allclose(means, [0.75, 1.0, 0.0])
        np.testing.assert_allclose(variances, [0.6875, 1.5, 0.0])


class NormalizationTests(unittest.TestCase):
    def test_cpm_log1p_matches_dense_and_sparse(self):
        counts = np.array([[1, 0, 3], [1, 2, 1]], dtype=np.float32)
        dense = normalize_counts_cpm_log1p(counts)
        sparse_result = normalize_counts_cpm_log1p(sparse.csr_matrix(counts)).toarray()
        np.testing.assert_allclose(sparse_result, dense, rtol=1e-6)
        self.assertTrue(np.isfinite(dense).all())

    def test_gene_selection_and_scaling_are_fit_only_on_training_cells(self):
        train = np.array([[1, 2, 3], [0, 1, 0], [5, 5, 5]], dtype=np.float32)
        held_out = np.array([[1000], [0], [500]], dtype=np.float32)
        transform = TrainFittedGeneTransform(top_genes=2).fit(train, ["a", "b", "c"])
        means_before = transform.means_.copy()
        transformed = transform.transform(np.concatenate([train, held_out], axis=1))
        self.assertEqual(transformed.shape, (4, 2))
        np.testing.assert_array_equal(transform.means_, means_before)
        with self.assertRaises(RuntimeError):
            TrainFittedGeneTransform(top_genes=1).transform(train)


class SplitTests(unittest.TestCase):
    def test_cell_split_has_no_cell_overlap(self):
        meta = metadata_frame(100)
        parts = split_cells(meta, strategy="cell", label_column="annotation", random_seed=17)
        assert_disjoint_cells(parts.train, parts.validation, parts.test)
        self.assertEqual(len(parts.train) + len(parts.validation) + len(parts.test), len(meta))

    def test_default_group_split_holds_out_complete_fetus_groups(self):
        meta = metadata_frame(100)
        parts = split_cells(meta, strategy="group", group_column="Fetus", random_seed=17)
        sets = [set(meta.iloc[idx]["Fetus"]) for idx in (parts.train, parts.validation, parts.test)]
        self.assertFalse(sets[0] & sets[1])
        self.assertFalse(sets[0] & sets[2])
        self.assertFalse(sets[1] & sets[2])
        self.assertEqual(parts.strategy, "group")


if __name__ == "__main__":
    unittest.main()
