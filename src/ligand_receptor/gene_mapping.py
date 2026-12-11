"""Conservative mapping between expression identifiers and CellPhoneDB genes."""
from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Iterable

import pandas as pd

ENSEMBL_PATTERN = re.compile(r"^(?P<symbol>.+)_?(?P<ensembl>ENSG\d+(?:\.\d+)?)$")


def _clean(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    return str(value).strip()


def _strip_ensembl_version(value: str) -> str:
    return re.sub(r"\.\d+$", "", value)


def map_expression_gene_ids(
    expression_ids: Iterable[str],
    genes: pd.DataFrame,
) -> pd.DataFrame:
    """Map IDs by Ensembl first, then symbol aliases; preserve ambiguous matches.

    Common dataset IDs such as ``TNMD_ENSG00000000005`` are split into the
    symbol and Ensembl components. No fuzzy matching or inferred aliases are used.
    Each output row represents one distinct expression ID; candidate Ensembl IDs
    and symbols are tuple-valued when the source mapping is ambiguous.
    """
    required = {"gene_name", "hgnc_symbol", "ensembl", "uniprot"}
    if not required.issubset(genes.columns):
        raise ValueError(f"Gene mapping table lacks columns: {sorted(required - set(genes.columns))}")

    by_ensembl: dict[str, set[tuple[str, str]]] = defaultdict(set)
    by_symbol: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for row in genes.itertuples(index=False):
        record = row._asdict()
        ensembl = _strip_ensembl_version(_clean(record["ensembl"]))
        symbol = _clean(record["hgnc_symbol"]) or _clean(record["gene_name"])
        if ensembl:
            by_ensembl[ensembl].add((ensembl, symbol))
        for alias in (_clean(record["gene_name"]), _clean(record["hgnc_symbol"])):
            if alias:
                by_symbol[alias.upper()].add((ensembl, symbol))

    result: list[dict[str, object]] = []
    for expression_id in expression_ids:
        original = _clean(expression_id)
        value = original
        if value.startswith("ENSG"):
            ens = _strip_ensembl_version(value)
            candidates = by_ensembl.get(ens, set())
            method = "ensembl"
        else:
            match = ENSEMBL_PATTERN.match(value)
            if match:
                ens = _strip_ensembl_version(match.group("ensembl"))
                candidates = by_ensembl.get(ens, set())
                method = "composite_ensembl"
            else:
                ens = ""
                candidates = by_symbol.get(value.upper(), set())
                method = "symbol"
        candidates = {(ens_id, symbol) for ens_id, symbol in candidates if ens_id or symbol}
        if not candidates:
            status = "unmapped"
        elif len(candidates) == 1:
            status = "mapped"
        else:
            status = "ambiguous"
        result.append(
            {
                "expression_id": original,
                "match_method": method,
                "mapping_status": status,
                "candidate_ensembl": tuple(sorted({item[0] for item in candidates if item[0]})),
                "candidate_symbols": tuple(sorted({item[1] for item in candidates if item[1]})),
                "candidate_count": len(candidates),
            }
        )
    return pd.DataFrame(result)


def uniprot_gene_map(genes: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Return UniProt-to-gene rows without collapsing one-to-many source mappings."""
    required = {"uniprot", "gene_name", "hgnc_symbol", "ensembl"}
    if not required.issubset(genes.columns):
        raise ValueError(f"Gene mapping table lacks columns: {sorted(required - set(genes.columns))}")
    clean = genes.copy()
    clean["uniprot"] = clean["uniprot"].map(_clean)
    clean = clean[clean["uniprot"].ne("")]
    return {key: group.drop_duplicates().reset_index(drop=True) for key, group in clean.groupby("uniprot", sort=False)}
