"""Annotation-level expression summaries and CPDB-inspired interaction testing.

This is a transparent expression association statistic, not a communication
probability or a physical interaction claim.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import time
from scipy import sparse

from .database_loader import CellPhoneDBTables
from .expression_analysis import ExpressionPreparation


@dataclass(frozen=True)
class AnalysisResult:
    scores: pd.DataFrame
    coverage: pd.DataFrame
    summary: dict[str, object]


@dataclass(frozen=True)
class _ProteinExpressionBase:
    protein_expression: sparse.csr_matrix
    gene_presence_by_protein: sparse.csr_matrix
    protein_gene_counts: np.ndarray
    protein_names: tuple[str, ...]
    protein_genes: dict[str, tuple[str, ...]]


def interaction_expression_score(ligand_expression: float, receptor_expression: float) -> float:
    """Arithmetic mean of normalized ligand and receptor complex expression."""
    return (float(ligand_expression) + float(receptor_expression)) / 2.0


def passes_expression_threshold(percent_expressing: float, threshold: float = 10.0) -> bool:
    """Return whether the inclusive cell-prevalence gate is met."""
    if not 0 <= threshold <= 100:
        raise ValueError("threshold must be in [0, 100]")
    return bool(np.isfinite(percent_expressing) and percent_expressing >= threshold)


def empirical_p_value(observed: float, null_values: np.ndarray) -> float:
    """Conservative upper-tail finite-sample empirical p-value."""
    null = np.asarray(null_values, dtype=float)
    if not np.isfinite(observed) or not np.isfinite(null).all():
        raise ValueError("Observed and null statistics must be finite")
    return float((1 + np.count_nonzero(null >= observed)) / (len(null) + 1))


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values, preserving input order."""
    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1 or np.any((p < 0) | (p > 1) | ~np.isfinite(p)):
        raise ValueError("p-values must be a finite one-dimensional array in [0, 1]")
    n = len(p)
    if n == 0:
        return p.copy()
    order = np.argsort(p, kind="stable")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty(n, dtype=float)
    adjusted[order] = np.minimum(ranked, 1.0)
    return adjusted


def _protein_expression(prep: ExpressionPreparation, db: CellPhoneDBTables, labels: np.ndarray,
                        threshold: float, base: _ProteinExpressionBase | None = None
                        ) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], dict[str, tuple[str, ...]], _ProteinExpressionBase]:
    """Aggregate sparse gene rows to UniProt proteins and annotation groups."""
    if base is None:
        id_index = {gene: i for i, gene in enumerate(prep.gene_ids)}
        by_protein: dict[str, list[int]] = {}
        protein_genes: dict[str, tuple[str, ...]] = {}
        for protein, frame in db.genes.dropna(subset=["ensembl"]).groupby("uniprot"):
            genes = tuple(dict.fromkeys(str(x) for x in frame.ensembl if str(x) in id_index))
            if genes:
                by_protein[str(protein)] = [id_index[x] for x in genes]
                protein_genes[str(protein)] = genes
        protein_names = list(by_protein)
        map_rows, map_cols, map_vals = [], [], []
        presence_vals = []
        for pi, protein in enumerate(protein_names):
            rows = by_protein[protein]
            map_rows.extend([pi] * len(rows)); map_cols.extend(rows)
            map_vals.extend([1.0 / len(rows)] * len(rows))
            presence_vals.extend([1.0] * len(rows))
        shape = (len(protein_names), len(prep.gene_ids))
        protein_gene_map = sparse.csr_matrix((map_vals, (map_rows, map_cols)), shape=shape, dtype=np.float32)
        presence_map = sparse.csr_matrix((presence_vals, (map_rows, map_cols)), shape=shape, dtype=np.float32)
        protein_x = (protein_gene_map @ prep.gene_expression).tocsr()
        gene_presence = prep.gene_expression.copy()
        gene_presence.data[:] = 1.0
        detected = (presence_map @ gene_presence).tocsr()
        base = _ProteinExpressionBase(protein_x, detected,
                                      np.array([len(by_protein[p]) for p in protein_names], dtype=float),
                                      tuple(protein_names), protein_genes)
    types = list(dict.fromkeys(labels.tolist()))
    type_index = {name: i for i, name in enumerate(types)}
    cell_type_codes = np.array([type_index[x] for x in labels], dtype=np.int32)
    membership = sparse.csr_matrix((np.ones(len(labels), dtype=np.float32),
                                    (np.arange(len(labels)), cell_type_codes)),
                                   shape=(len(labels), len(types)))
    counts = np.bincount(cell_type_codes, minlength=len(types)).astype(float)
    group_means = (base.protein_expression @ membership).toarray() / counts[None, :]
    group_detection = (base.gene_presence_by_protein @ membership).toarray() / counts[None, :]
    group_pcts = group_detection / base.protein_gene_counts[:, None] * 100.0
    means = {protein: group_means[i] for i, protein in enumerate(base.protein_names)}
    pcts = {protein: group_pcts[i] for i, protein in enumerate(base.protein_names)}
    return means, pcts, base.protein_genes, base


def _partner_components(key: str, is_complex: bool, db: CellPhoneDBTables) -> tuple[str, ...]:
    if is_complex:
        row = db.complexes.loc[db.complexes.complex_name.astype(str).eq(str(key))]
        return tuple(row.iloc[0].subunit_uniprot) if len(row) else ()
    return (str(key),)


def _complex_stat(components: tuple[str, ...], means: dict[str, np.ndarray], pcts: dict[str, np.ndarray],
                  threshold: float) -> tuple[np.ndarray, np.ndarray, bool]:
    if not components or any(c not in means for c in components):
        return np.array([]), np.array([]), False
    # CPDB-inspired minimum-subunit rule; all required subunits must be present.
    return np.min(np.vstack([means[c] for c in components]), axis=0), \
        np.min(np.vstack([pcts[c] for c in components]), axis=0), True


def run_interaction_analysis(prep: ExpressionPreparation, db: CellPhoneDBTables, *,
                             expression_threshold: float = 10.0, permutations: int = 1000,
                             random_seed: int = 42, fdr_alpha: float = 0.05,
                             max_interactions: int | None = None,
                             interaction_ids: list[str] | tuple[str, ...] | None = None,
                             profile: bool = False) -> AnalysisResult:
    """Score directed annotation pairs and test by permuting annotation labels.

    The label shuffle preserves cell counts by annotation and keeps expression
    fixed. Null means are recomputed from scratch. Only observed pairs passing
    both partner expression-percentage gates receive p-values.
    """
    if not 0 <= expression_threshold <= 100:
        raise ValueError("expression_threshold must be in [0, 100]")
    if permutations < 1:
        raise ValueError("permutations must be at least 1")
    if not 0 < fdr_alpha < 1:
        raise ValueError("fdr_alpha must be in (0, 1)")
    if max_interactions is not None and max_interactions < 1:
        raise ValueError("max_interactions must be positive")
    if max_interactions is not None and interaction_ids is not None:
        raise ValueError("Use either max_interactions or interaction_ids, not both")
    labels = np.asarray(prep.cell_labels, dtype=object)
    if prep.gene_expression.shape[1] != len(labels):
        raise ValueError("Expression columns and annotation labels are misaligned")
    types = list(dict.fromkeys(labels.tolist()))
    observed_means, observed_pcts, protein_genes, protein_base = _protein_expression(
        prep, db, labels, expression_threshold)
    interaction_rows = db.sqlite_interactions
    if interaction_ids is not None:
        requested = [str(x).strip() for x in interaction_ids]
        if not requested or any(not x for x in requested) or len(set(requested)) != len(requested):
            raise ValueError("interaction_ids must be nonempty, unique identifiers")
        available_ids = set(interaction_rows.id_cp_interaction.astype(str))
        missing_ids = [x for x in requested if x not in available_ids]
        if missing_ids:
            raise ValueError(f"Requested interaction IDs are absent from CellPhoneDB v2.0.0: {missing_ids[:10]}")
        interaction_rows = interaction_rows.set_index("id_cp_interaction").loc[requested].reset_index()
    elif max_interactions is not None:
        # Stable database order makes the development subset reproducible.
        interaction_rows = interaction_rows.head(max_interactions).copy()
    scoring_started = time.perf_counter()
    metadata = db.interactions.set_index("id_cp_interaction", drop=False)
    components_by_id: dict[str, tuple[tuple[str, ...], tuple[str, ...], bool]] = {}
    coverage_rows = []
    coverage_by_id: dict[str, dict[str, object]] = {}
    # Result descriptors are formed once; unavailable/ambiguous records remain explicit.
    for row in interaction_rows.itertuples(index=False):
        iid = str(row.id_cp_interaction)
        a, b = str(row.partner_a), str(row.partner_b)
        ac = _partner_components(a, bool(row.partner_a_is_complex), db)
        bc = _partner_components(b, bool(row.partner_b_is_complex), db)
        both_mapped = bool(ac and bc and all(x in observed_means for x in ac + bc))
        direction_ok = bool(row.partner_a_receptor) != bool(row.partner_b_receptor)
        if row.partner_a_receptor:
            ligand_key, receptor_key, lig_c, rec_c = b, a, bc, ac
        elif row.partner_b_receptor:
            ligand_key, receptor_key, lig_c, rec_c = a, b, ac, bc
        else:
            ligand_key, receptor_key, lig_c, rec_c = a, b, ac, bc
        components_by_id[iid] = (lig_c, rec_c, direction_ok)
        _, _, lig_ok = _complex_stat(lig_c, observed_means, observed_pcts, expression_threshold)
        _, _, rec_ok = _complex_stat(rec_c, observed_means, observed_pcts, expression_threshold)
        coverage_row = {"interaction_id": iid, "both_partners_mapped": both_mapped,
                              "all_required_subunits_available": lig_ok and rec_ok,
                              "direction_resolvable": direction_ok, "passes_expression_threshold": False}
        coverage_rows.append(coverage_row)
        coverage_by_id[iid] = coverage_row

    records: list[dict[str, object]] = []
    tested_refs: list[int] = []
    for row in interaction_rows.itertuples(index=False):
        iid = str(row.id_cp_interaction)
        lig_c, rec_c, direction_ok = components_by_id[iid]
        lig_key = str(row.partner_b if row.partner_a_receptor else row.partner_a)
        rec_key = str(row.partner_a if row.partner_a_receptor else row.partner_b)
        lig_mean, lig_pct, lig_ok = _complex_stat(lig_c, observed_means, observed_pcts, expression_threshold)
        rec_mean, rec_pct, rec_ok = _complex_stat(rec_c, observed_means, observed_pcts, expression_threshold)
        for sender in range(len(types)):
            for receiver in range(len(types)):
                available = lig_ok and rec_ok and direction_ok
                lm = float(lig_mean[sender]) if available else np.nan
                rm = float(rec_mean[receiver]) if available else np.nan
                lp = float(lig_pct[sender]) if available else np.nan
                rp = float(rec_pct[receiver]) if available else np.nan
                passes = bool(available and passes_expression_threshold(lp, expression_threshold)
                              and passes_expression_threshold(rp, expression_threshold))
                rec = {"sender_cell_type": types[sender], "receiver_cell_type": types[receiver],
                       "ligand": lig_key, "receptor": rec_key, "ligand_subunits": ";".join(lig_c),
                       "receptor_subunits": ";".join(rec_c),
                       "ligand_genes": ";".join(g for p in lig_c for g in protein_genes.get(p, ())),
                       "receptor_genes": ";".join(g for p in rec_c for g in protein_genes.get(p, ())),
                       "ligand_expression": lm, "receptor_expression": rm,
                       "ligand_percent_expressing": lp, "receptor_percent_expressing": rp,
                       "interaction_expression_score": interaction_expression_score(lm, rm) if available else np.nan,
                       "empirical_p_value": np.nan, "adjusted_p_value": np.nan,
                       "database_interaction_id": iid,
                       "status": "tested" if passes else ("below_expression_threshold" if available else "unavailable_or_ambiguous")}
                records.append(rec)
                if passes:
                    tested_refs.append(len(records) - 1)
                    coverage_by_id[iid]["passes_expression_threshold"] = True

    if profile:
        print(f"[profile] interaction scoring: {time.perf_counter() - scoring_started:.3f}s", flush=True)
    rng = np.random.default_rng(random_seed)
    null_counts = np.zeros(len(tested_refs), dtype=np.int64)
    observed_scores = np.array([records[i]["interaction_expression_score"] for i in tested_refs], dtype=float)
    permutation_started = time.perf_counter()
    for _ in range(permutations):
        permuted = rng.permutation(labels)
        p_means, p_pcts, _, _ = _protein_expression(prep, db, permuted, expression_threshold, protein_base)
        partner_stats: dict[tuple[str, ...], tuple[np.ndarray, np.ndarray, bool]] = {}
        for j, ref in enumerate(tested_refs):
            record = records[ref]
            lig_c = tuple(filter(None, str(record["ligand_subunits"]).split(";")))
            rec_c = tuple(filter(None, str(record["receptor_subunits"]).split(";")))
            sender = types.index(record["sender_cell_type"]); receiver = types.index(record["receiver_cell_type"])
            if lig_c not in partner_stats:
                partner_stats[lig_c] = _complex_stat(lig_c, p_means, p_pcts, expression_threshold)
            if rec_c not in partner_stats:
                partner_stats[rec_c] = _complex_stat(rec_c, p_means, p_pcts, expression_threshold)
            lm, lp, lok = partner_stats[lig_c]
            rm, rp, rok = partner_stats[rec_c]
            if lok and rok:
                score = interaction_expression_score(lm[sender], rm[receiver])
                null_counts[j] += score >= observed_scores[j]
    if profile:
        print(f"[profile] permutations ({permutations}): {time.perf_counter() - permutation_started:.3f}s", flush=True)
    pvals = (1 + null_counts) / (permutations + 1)
    qvals = benjamini_hochberg(pvals)
    for j, ref in enumerate(tested_refs):
        records[ref]["empirical_p_value"] = float(pvals[j])
        records[ref]["adjusted_p_value"] = float(qvals[j])
        records[ref]["status"] = "significant" if qvals[j] <= fdr_alpha else "not_significant"
    coverage = pd.DataFrame(coverage_rows).drop_duplicates("interaction_id").reset_index(drop=True)
    score_frame = pd.DataFrame(records)
    development_subset = bool(max_interactions is not None or prep.coverage.get("max_genes") is not None
                              or prep.coverage.get("max_cells") is not None)
    score_frame["development_only_subset"] = development_subset
    coverage["development_only_subset"] = development_subset
    summary = {"database_version": "v2.0.0", "interactions": len(interaction_rows),
               "both_partners_mapped": int(coverage.both_partners_mapped.sum()),
               "all_required_subunits_available": int(coverage.all_required_subunits_available.sum()),
               "interactions_passing_expression_threshold": int(coverage.passes_expression_threshold.sum()),
               "statistically_significant_interaction_cell_type_pairs": int((score_frame.status == "significant").sum()),
               "permutations": permutations, "random_seed": random_seed,
               "development_only_interaction_subset": max_interactions is not None or interaction_ids is not None,
               "interaction_limit": max_interactions,
               "selected_interaction_ids": list(interaction_ids) if interaction_ids is not None else None,
               "expression_threshold_percent": expression_threshold, "fdr_alpha": fdr_alpha,
               "score": "arithmetic mean of normalized ligand and receptor complex expression"}
    return AnalysisResult(score_frame, coverage, summary)
