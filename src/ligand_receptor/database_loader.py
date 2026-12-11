"""Load and validate versioned CellPhoneDB input tables."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import sqlite3

import pandas as pd

from .complex_parser import ComplexParseResult, parse_complex_definitions
from .gene_mapping import map_expression_gene_ids, uniprot_gene_map

TABLE_COLUMNS = {
    "interaction_input.csv": {"id_cp_interaction", "partner_a", "partner_b", "annotation_strategy", "source"},
    "gene_input.csv": {"gene_name", "uniprot", "hgnc_symbol", "ensembl"},
    "protein_input.csv": {"uniprot", "protein_name"},
    "complex_input.csv": {"complex_name", "uniprot_1", "uniprot_2"},
}


@dataclass(frozen=True)
class CellPhoneDBTables:
    interactions: pd.DataFrame
    genes: pd.DataFrame
    proteins: pd.DataFrame
    complexes: pd.DataFrame
    complex_subunits: pd.DataFrame
    interaction_partners: pd.DataFrame
    sqlite_interactions: pd.DataFrame
    sqlite_schema: dict[str, list[str]]
    validation: dict[str, int]


def verify_provenance_manifest(database_dir: str | Path) -> dict[str, object]:
    """Validate downloaded file sizes/checksums against provenance.json."""
    root = Path(database_dir)
    manifest_path = root / "provenance.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Database provenance manifest is missing: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if not manifest.get("database_version") or not manifest.get("files"):
        raise ValueError("Provenance manifest must contain database_version and file checksums")
    for filename, expected in manifest["files"].items():
        path = root / filename
        if not path.is_file():
            raise FileNotFoundError(f"Manifest file is missing: {path}")
        if path.stat().st_size != expected["bytes"]:
            raise ValueError(f"File size does not match provenance manifest: {filename}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != expected["sha256"]:
            raise ValueError(f"SHA-256 does not match provenance manifest: {filename}")
    return manifest


def validate_database_tables(
    interactions: pd.DataFrame,
    genes: pd.DataFrame,
    proteins: pd.DataFrame,
    complexes: pd.DataFrame,
) -> dict[str, int]:
    """Validate required columns, identifiers, and primary-key uniqueness."""
    tables = {
        "interaction_input.csv": interactions,
        "gene_input.csv": genes,
        "protein_input.csv": proteins,
        "complex_input.csv": complexes,
    }
    for name, frame in tables.items():
        missing = TABLE_COLUMNS[name] - set(frame.columns)
        if missing:
            raise ValueError(f"{name} missing required columns: {sorted(missing)}")
        if frame.empty:
            raise ValueError(f"{name} has no records")
    for column, frame, label in [
        ("id_cp_interaction", interactions, "interaction"),
        ("complex_name", complexes, "complex"),
        ("uniprot", proteins, "protein UniProt"),
    ]:
        if frame[column].isna().any() or frame[column].astype(str).str.strip().eq("").any():
            raise ValueError(f"{label} identifiers cannot be empty")
        dup = frame.loc[frame[column].duplicated(keep=False), column].astype(str).unique()
        if len(dup):
            raise ValueError(f"Duplicate {label} IDs: {dup[:10].tolist()}")
    for name, frame, columns in [
        ("interaction", interactions, ["partner_a", "partner_b"]),
        # HGNC is a useful alias but is intentionally optional in this release
        # (the official IGF2 Ensembl alias has no HGNC symbol).
        ("gene", genes, ["gene_name", "uniprot", "ensembl"]),
        ("protein", proteins, ["uniprot"]),
    ]:
        if frame[columns].isna().any().any() or frame[columns].astype(str).apply(lambda col: col.str.strip().eq("")).any().any():
            raise ValueError(f"{name} records contain missing required identifiers")
    return {
        "interactions": len(interactions),
        "genes": len(genes),
        "proteins": len(proteins),
        "complexes": len(complexes),
    }


def _resolve_partner_rows(
    interactions: pd.DataFrame,
    genes: pd.DataFrame,
    complexes: pd.DataFrame,
    complex_subunits: pd.DataFrame,
) -> pd.DataFrame:
    gene_by_uniprot = uniprot_gene_map(genes)
    complex_names = set(complexes["complex_name"].astype(str))
    subunits_by_complex = {name: group for name, group in complex_subunits.groupby("complex_name", sort=False)}
    rows: list[dict[str, object]] = []
    for interaction in interactions.to_dict(orient="records"):
        for side in ("a", "b"):
            key = str(interaction[f"partner_{side}"]).strip()
            interaction_id = interaction["id_cp_interaction"]
            if key in complex_names:
                components = subunits_by_complex.get(key)
                if components is None or components.empty:
                    rows.append({"id_cp_interaction": interaction_id, "side": side, "partner_key": key, "partner_type": "complex", "uniprot": None, "hgnc_symbol": None, "ensembl": None, "mapping_status": "missing_complex_definition"})
                else:
                    for component in components.to_dict(orient="records"):
                        rows.append({"id_cp_interaction": interaction_id, "side": side, "partner_key": key, "partner_type": "complex", **{k: component.get(k) for k in ("uniprot", "hgnc_symbol", "ensembl", "mapping_status")}})
            elif key in gene_by_uniprot:
                for gene in gene_by_uniprot[key].to_dict(orient="records"):
                    rows.append({"id_cp_interaction": interaction_id, "side": side, "partner_key": key, "partner_type": "protein", "uniprot": key, "hgnc_symbol": gene["hgnc_symbol"], "ensembl": gene["ensembl"], "mapping_status": "mapped"})
            else:
                candidates = genes[
                    genes["gene_name"].astype(str).str.upper().eq(key.upper())
                    | genes["hgnc_symbol"].astype(str).str.upper().eq(key.upper())
                ].drop_duplicates(["gene_name", "hgnc_symbol", "ensembl"])
                if candidates.empty:
                    rows.append({"id_cp_interaction": interaction_id, "side": side, "partner_key": key, "partner_type": "unresolved", "uniprot": None, "hgnc_symbol": None, "ensembl": None, "mapping_status": "unresolved_partner"})
                else:
                    for gene in candidates.to_dict(orient="records"):
                        rows.append({"id_cp_interaction": interaction_id, "side": side, "partner_key": key, "partner_type": "gene_alias", "uniprot": gene["uniprot"], "hgnc_symbol": gene["hgnc_symbol"], "ensembl": gene["ensembl"], "mapping_status": "mapped"})
    return pd.DataFrame(rows)


def load_cellphonedb_database(
    database_dir: str | Path,
    *,
    strict_complexes: bool = True,
) -> CellPhoneDBTables:
    """Load pinned CellPhoneDB v2.0.0 tables without rewriting source files."""
    root = Path(database_dir)
    data_dir = root / "data" if (root / "data").is_dir() else root
    manifest = verify_provenance_manifest(data_dir)
    if manifest["database_version"] != "v2.0.0":
        raise ValueError(
            f"This integration is pinned to v2.0.0; received {manifest['database_version']!r}"
        )
    metadata_path = data_dir / "metadata.json"
    if not metadata_path.is_file():
        raise FileNotFoundError(f"CellPhoneDB release metadata is missing: {metadata_path}")
    release_metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    if release_metadata.get("database_version") != manifest["database_version"]:
        raise ValueError("Release metadata version disagrees with the provenance manifest")
    frames: dict[str, pd.DataFrame] = {}
    for filename in TABLE_COLUMNS:
        path = data_dir / filename
        if not path.is_file():
            raise FileNotFoundError(f"Required CellPhoneDB table is missing: {path}")
        frames[filename] = pd.read_csv(path, dtype=str, keep_default_na=False, low_memory=False)
    interaction = frames["interaction_input.csv"]
    genes = frames["gene_input.csv"]
    proteins = frames["protein_input.csv"]
    complex_table = frames["complex_input.csv"]
    validation = validate_database_tables(interaction, genes, proteins, complex_table)
    parsed: ComplexParseResult = parse_complex_definitions(complex_table, genes, strict=strict_complexes)
    partners = _resolve_partner_rows(interaction, genes, complex_table, parsed.subunits)
    sqlite_path = data_dir / "cellphone.db"
    if not sqlite_path.is_file():
        raise FileNotFoundError(f"Official SQLite database is missing: {sqlite_path}")
    with sqlite3.connect(sqlite_path) as connection:
        integrity = connection.execute("PRAGMA integrity_check").fetchone()[0]
        if integrity != "ok":
            raise ValueError(f"CellPhoneDB SQLite integrity check failed: {integrity}")
        sqlite_schema: dict[str, list[str]] = {}
        available_tables = {
            row[0]
            for row in connection.execute("SELECT name FROM sqlite_master WHERE type='table'")
        }
        expected_tables = {
            "interaction_table", "multidata_table", "protein_table", "gene_table",
            "complex_table", "complex_composition_table",
        }
        missing_tables = expected_tables - available_tables
        if missing_tables:
            raise ValueError(f"CellPhoneDB SQLite schema missing tables: {sorted(missing_tables)}")
        for table in sorted(expected_tables):
            sqlite_schema[table] = [row[1] for row in connection.execute(f'PRAGMA table_info("{table}")')]
        sqlite_interactions = pd.read_sql_query(
            """SELECT i.id_cp_interaction, a.name AS partner_a, b.name AS partner_b,
                      i.source, i.annotation_strategy,
                      a.is_complex AS partner_a_is_complex, b.is_complex AS partner_b_is_complex,
                      a.receptor AS partner_a_receptor, b.receptor AS partner_b_receptor
               FROM interaction_table AS i
               JOIN multidata_table AS a ON a.id_multidata = i.multidata_1_id
               JOIN multidata_table AS b ON b.id_multidata = i.multidata_2_id""",
            connection,
        )
        sqlite_interaction_count = connection.execute("SELECT COUNT(*) FROM interaction_table").fetchone()[0]
        sqlite_complex_count = connection.execute("SELECT COUNT(*) FROM complex_table").fetchone()[0]
        sqlite_component_count = connection.execute("SELECT COUNT(*) FROM complex_composition_table").fetchone()[0]
        sqlite_gene_count = connection.execute("SELECT COUNT(*) FROM gene_table").fetchone()[0]
        sqlite_protein_count = connection.execute("SELECT COUNT(*) FROM protein_table").fetchone()[0]
        if sqlite_interaction_count != len(interaction) or set(sqlite_interactions.id_cp_interaction) != set(interaction.id_cp_interaction):
            raise ValueError("SQLite interaction records disagree with the v2 input interaction table")
        input_partner_pairs = interaction.set_index("id_cp_interaction")[["partner_a", "partner_b"]].sort_index()
        sqlite_partner_pairs = sqlite_interactions.set_index("id_cp_interaction")[["partner_a", "partner_b"]].sort_index()
        if not input_partner_pairs.equals(sqlite_partner_pairs):
            raise ValueError("SQLite interaction partners disagree with interaction_input.csv")
        if sqlite_complex_count != len(complex_table):
            raise ValueError("SQLite complex records disagree with complex_input.csv")
        if sqlite_gene_count != len(genes) or sqlite_protein_count != len(proteins):
            raise ValueError("SQLite gene/protein mapping counts disagree with v2 input tables")
        expected_components = int(parsed.complexes["subunit_count"].sum())
        if sqlite_component_count != expected_components:
            raise ValueError("SQLite complex subunit relationships disagree with complex_input.csv")
        validation["sqlite_genes"] = int(sqlite_gene_count)
        validation["sqlite_proteins"] = int(sqlite_protein_count)
        validation["sqlite_complex_components"] = int(sqlite_component_count)
    validation["multi_subunit_complexes"] = int(parsed.complexes["subunit_count"].ge(2).sum())
    validation["unresolved_partner_rows"] = int(partners["mapping_status"].ne("mapped").sum())
    if validation["unresolved_partner_rows"]:
        unresolved = partners.loc[partners["mapping_status"].ne("mapped"), ["id_cp_interaction", "partner_key", "mapping_status"]].drop_duplicates()
        raise ValueError(f"Unresolved interaction partners: {unresolved.head(10).to_dict(orient='records')}")
    return CellPhoneDBTables(
        interactions=interaction,
        genes=genes,
        proteins=proteins,
        complexes=parsed.complexes,
        complex_subunits=parsed.subunits,
        interaction_partners=partners,
        sqlite_interactions=sqlite_interactions,
        sqlite_schema=sqlite_schema,
        validation=validation,
    )


def map_dataset_identifiers(expression_gene_ids: list[str], database: CellPhoneDBTables) -> pd.DataFrame:
    """Map dataset gene IDs against database gene table, retaining status rows."""
    return map_expression_gene_ids(expression_gene_ids, database.genes)
