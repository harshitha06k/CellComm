import unittest
from pathlib import Path

import pandas as pd

from src.ligand_receptor.database_loader import (
    load_cellphonedb_database,
    validate_database_tables,
)
from src.ligand_receptor.gene_mapping import map_expression_gene_ids

ROOT = Path(__file__).resolve().parent.parent
V2_DIR = ROOT / "Data" / "database" / "cellphonedb_v2"


class DatabaseLoaderTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.db = load_cellphonedb_database(V2_DIR)

    def test_loads_real_v2_records_and_sqlite_schema(self):
        self.assertEqual(self.db.validation["interactions"], 1396)
        self.assertEqual(self.db.validation["genes"], 1252)
        self.assertEqual(self.db.validation["proteins"], 978)
        self.assertEqual(self.db.validation["complexes"], 112)
        self.assertEqual(len(self.db.sqlite_interactions), 1396)
        self.assertIn("id_cp_interaction", self.db.sqlite_schema["interaction_table"])
        self.assertIn("multidata_1_id", self.db.sqlite_schema["interaction_table"])
        self.assertEqual(self.db.validation["unresolved_partner_rows"], 0)

    def test_duplicate_interaction_ids_are_rejected(self):
        inputs = {
            "interaction_input.csv": pd.read_csv(V2_DIR / "interaction_input.csv", dtype=str, keep_default_na=False),
            "gene_input.csv": pd.read_csv(V2_DIR / "gene_input.csv", dtype=str, keep_default_na=False),
            "protein_input.csv": pd.read_csv(V2_DIR / "protein_input.csv", dtype=str, keep_default_na=False),
            "complex_input.csv": pd.read_csv(V2_DIR / "complex_input.csv", dtype=str, keep_default_na=False),
        }
        inputs["interaction_input.csv"] = pd.concat(
            [inputs["interaction_input.csv"], inputs["interaction_input.csv"].iloc[[0]]],
            ignore_index=True,
        )
        with self.assertRaisesRegex(ValueError, "Duplicate interaction IDs"):
            validate_database_tables(
                inputs["interaction_input.csv"],
                inputs["gene_input.csv"],
                inputs["protein_input.csv"],
                inputs["complex_input.csv"],
            )

    def test_expression_gene_mapping_uses_ensembl_and_reports_unmapped(self):
        mapped = map_expression_gene_ids(
            ["ACE2_ENSG00000130234", "ENSG00000110680", "NCR3", "NOT_A_DATABASE_GENE"],
            self.db.genes,
        ).set_index("expression_id")
        self.assertEqual(mapped.loc["ACE2_ENSG00000130234", "mapping_status"], "mapped")
        self.assertEqual(mapped.loc["ENSG00000110680", "candidate_symbols"], ("CALCA",))
        self.assertEqual(mapped.loc["NCR3", "mapping_status"], "ambiguous")
        self.assertEqual(mapped.loc["NOT_A_DATABASE_GENE", "mapping_status"], "unmapped")

    def test_missing_interaction_identifiers_are_rejected(self):
        interactions = self.db.interactions.copy()
        interactions.loc[0, "partner_a"] = ""
        with self.assertRaisesRegex(ValueError, "missing required identifiers"):
            validate_database_tables(interactions, self.db.genes, self.db.proteins, pd.read_csv(V2_DIR / "complex_input.csv", dtype=str, keep_default_na=False))


if __name__ == "__main__":
    unittest.main()
