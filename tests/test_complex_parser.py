import unittest
from pathlib import Path

import pandas as pd

from src.ligand_receptor.complex_parser import parse_complex_definitions

ROOT = Path(__file__).resolve().parent.parent
V2_DIR = ROOT / "Data" / "database" / "cellphonedb_v2"


class ComplexParserTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.complexes = pd.read_csv(V2_DIR / "complex_input.csv", dtype=str, keep_default_na=False)
        cls.genes = pd.read_csv(V2_DIR / "gene_input.csv", dtype=str, keep_default_na=False)

    def test_parses_all_actual_v2_multisubunit_definitions(self):
        result = parse_complex_definitions(self.complexes, self.genes)
        self.assertEqual(len(result.complexes), 112)
        self.assertEqual(result.complexes.subunit_count.value_counts().to_dict(), {2: 106, 3: 6})
        self.assertEqual(result.complexes.resolution_status.value_counts().to_dict(), {"mapped": 112})
        self.assertEqual(result.subunits.mapping_status.value_counts().to_dict(), {"mapped": 232})

    def test_missing_subunit_is_not_treated_as_a_valid_complex(self):
        damaged = self.complexes.copy()
        damaged.loc[0, "uniprot_2"] = ""
        with self.assertRaisesRegex(ValueError, "Invalid complex definitions"):
            parse_complex_definitions(damaged, self.genes)

    def test_missing_gene_mapping_is_reported_and_strict_mode_rejects_it(self):
        candidate = self.complexes.iloc[0]
        accession = candidate["uniprot_1"]
        reduced_genes = self.genes.loc[self.genes.uniprot.ne(accession)].copy()
        result = parse_complex_definitions(self.complexes.iloc[[0]], reduced_genes, strict=False)
        missing = result.subunits.loc[result.subunits.mapping_status.eq("missing_gene_mapping")]
        self.assertEqual(missing.uniprot.tolist(), [accession])
        with self.assertRaisesRegex(ValueError, "missing gene mappings"):
            parse_complex_definitions(self.complexes.iloc[[0]], reduced_genes, strict=True)

    def test_duplicate_complex_ids_are_rejected(self):
        duplicated = pd.concat([self.complexes, self.complexes.iloc[[0]]], ignore_index=True)
        with self.assertRaisesRegex(ValueError, "Duplicate complex identifiers"):
            parse_complex_definitions(duplicated, self.genes)


if __name__ == "__main__":
    unittest.main()
