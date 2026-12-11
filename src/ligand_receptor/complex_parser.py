"""Parse CellPhoneDB complex subunits and resolve each UniProt mapping."""
from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

from .gene_mapping import uniprot_gene_map


@dataclass(frozen=True)
class ComplexParseResult:
    complexes: pd.DataFrame
    subunits: pd.DataFrame


def parse_complex_definitions(
    complex_table: pd.DataFrame,
    gene_table: pd.DataFrame,
    *,
    strict: bool = True,
) -> ComplexParseResult:
    """Resolve fixed UniProt subunit columns into an explicit long-form mapping.

    Empty subunit columns terminate the list. A defined complex must contain at
    least two subunits. Unknown UniProt-to-gene mappings remain visible as rows
    with ``missing_gene_mapping`` status; strict mode rejects them.
    """
    if "complex_name" not in complex_table:
        raise ValueError("Complex table requires complex_name")
    if complex_table["complex_name"].isna().any() or complex_table["complex_name"].astype(str).str.strip().eq("").any():
        raise ValueError("Complex identifiers cannot be empty")
    duplicates = complex_table.loc[complex_table["complex_name"].duplicated(keep=False), "complex_name"].astype(str).unique()
    if len(duplicates):
        raise ValueError(f"Duplicate complex identifiers: {duplicates[:5].tolist()}")
    slot_columns = sorted(
        (column for column in complex_table.columns if column.startswith("uniprot_")),
        key=lambda column: int(column.rsplit("_", 1)[1]),
    )
    if not slot_columns:
        raise ValueError("Complex table has no uniprot_N subunit columns")
    gene_map = uniprot_gene_map(gene_table)
    subunit_rows: list[dict[str, object]] = []
    complex_rows: list[dict[str, object]] = []
    invalid: list[str] = []

    for record in complex_table.to_dict(orient="records"):
        name = str(record["complex_name"]).strip()
        accessions: list[str] = []
        gap_seen = False
        for column in slot_columns:
            raw = record.get(column)
            accession = "" if pd.isna(raw) else str(raw).strip()
            if not accession:
                gap_seen = True
                continue
            if gap_seen:
                invalid.append(name)
            accessions.append(accession)
        if len(accessions) < 2:
            invalid.append(name)
        component_symbols: set[str] = set()
        component_ensembl: set[str] = set()
        missing: list[str] = []
        for slot, accession in enumerate(accessions, start=1):
            rows = gene_map.get(accession)
            if rows is None or rows.empty:
                missing.append(accession)
                subunit_rows.append(
                    {
                        "complex_name": name,
                        "subunit_index": slot,
                        "uniprot": accession,
                        "gene_name": None,
                        "hgnc_symbol": None,
                        "ensembl": None,
                        "mapping_status": "missing_gene_mapping",
                    }
                )
                continue
            for gene in rows.to_dict(orient="records"):
                symbol = str(gene["hgnc_symbol"] or gene["gene_name"] or "").strip()
                ensembl = str(gene["ensembl"] or "").strip()
                if symbol:
                    component_symbols.add(symbol)
                if ensembl:
                    component_ensembl.add(ensembl)
                subunit_rows.append(
                    {
                        "complex_name": name,
                        "subunit_index": slot,
                        "uniprot": accession,
                        "gene_name": gene["gene_name"],
                        "hgnc_symbol": gene["hgnc_symbol"],
                        "ensembl": gene["ensembl"],
                        "mapping_status": "mapped",
                    }
                )
        complex_rows.append(
            {
                "complex_name": name,
                "subunit_count": len(accessions),
                "subunit_uniprot": tuple(accessions),
                "subunit_symbols": tuple(sorted(component_symbols)),
                "subunit_ensembl": tuple(sorted(component_ensembl)),
                "missing_uniprot_mappings": tuple(missing),
                "resolution_status": "mapped" if not missing else "partially_mapped",
            }
        )
    if strict and invalid:
        raise ValueError(f"Invalid complex definitions (fewer than 2 subunits or slot gaps): {sorted(set(invalid))[:10]}")
    subunits = pd.DataFrame(subunit_rows)
    unresolved = subunits.loc[subunits["mapping_status"].ne("mapped"), "complex_name"].unique().tolist()
    if strict and len(unresolved):
        raise ValueError(f"Complex subunits missing gene mappings: {unresolved[:10]}")
    return ComplexParseResult(pd.DataFrame(complex_rows), subunits)
