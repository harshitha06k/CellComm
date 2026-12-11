"""Command-line entry point for annotation-based expression scoring."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

from scipy import sparse

from src.ligand_receptor.bounded_analysis import run_interaction_analysis_bounded
from src.ligand_receptor.database_loader import load_cellphonedb_database
from src.ligand_receptor.expression_analysis import ExpressionPreparation, prepare_expression_from_raw
from src.preprocessing.data_loader import load_metadata


PROJECT_ROOT = Path(__file__).resolve().parents[2]


def _project_path(value: str, parent: Path, option: str) -> Path:
    path = Path(value)
    if not path.is_absolute():
        path = PROJECT_ROOT / path
    path = path.resolve()
    allowed = parent.resolve()
    if not path.is_relative_to(allowed):
        raise ValueError(f"{option} must be inside {allowed} on the project drive")
    if path.drive.upper() != PROJECT_ROOT.drive.upper():
        raise ValueError(f"{option} must remain on the project drive ({PROJECT_ROOT.drive})")
    return path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expression", default=str(PROJECT_ROOT / "Data" / "raw_data_10x.txt"))
    parser.add_argument("--metadata", default=str(PROJECT_ROOT / "Data" / "meta_10x.txt"))
    parser.add_argument("--database", default=str(PROJECT_ROOT / "Data" / "database" / "cellphonedb_v2"))
    parser.add_argument("--cache", default="Data/processed/expression_sparse")
    parser.add_argument("--output", default="results/stage4_smoke")
    parser.add_argument("--permutations", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--threshold-percent", type=float, default=10.0)
    parser.add_argument("--max-cells", type=int)
    parser.add_argument("--max-genes", type=int, help="Development-only limit on mapped genes")
    parser.add_argument("--max-interactions", type=int, help="Development-only limit on v2 interaction records")
    parser.add_argument("--gene-list", help="Project-local text file of targeted Ensembl IDs, one per line")
    parser.add_argument("--interaction-list", help="Project-local text file of v2 interaction IDs, one per line")
    parser.add_argument("--profile", action="store_true", help="Print elapsed timings for each pipeline stage")
    parser.add_argument("--chunk-rows", type=int, default=128)
    parser.add_argument("--target-sum", type=float, default=10000.0)
    parser.add_argument("--result-batch-size", type=int, default=10000)
    parser.add_argument("--checkpoint-interval", type=int, default=10)
    args = parser.parse_args()
    cache = _project_path(args.cache, PROJECT_ROOT / "Data" / "processed" / "expression_sparse", "--cache")
    out = _project_path(args.output, PROJECT_ROOT / "results", "--output")
    expression = _project_path(args.expression, PROJECT_ROOT, "--expression")
    metadata = _project_path(args.metadata, PROJECT_ROOT, "--metadata")
    database = _project_path(args.database, PROJECT_ROOT, "--database")
    gene_list_path = _project_path(args.gene_list, PROJECT_ROOT, "--gene-list") if args.gene_list else None
    interaction_list_path = _project_path(args.interaction_list, PROJECT_ROOT, "--interaction-list") if args.interaction_list else None
    if args.max_genes is not None and gene_list_path is not None:
        raise ValueError("Use either --max-genes or --gene-list, not both")
    if args.max_interactions is not None and interaction_list_path is not None:
        raise ValueError("Use either --max-interactions or --interaction-list, not both")
    target_gene_ids = ([line.strip() for line in gene_list_path.read_text(encoding="utf-8").splitlines()
                        if line.strip()] if gene_list_path else None)
    interaction_ids = ([line.strip() for line in interaction_list_path.read_text(encoding="utf-8").splitlines()
                        if line.strip()] if interaction_list_path else None)
    checkpoint = out / "analysis_checkpoint.json"
    resume = checkpoint.is_file()
    if out.exists() and any(out.iterdir()) and not resume:
        raise FileExistsError(f"Refusing to overwrite nonempty output directory: {out}")
    out.mkdir(parents=True, exist_ok=True)
    stage = time.perf_counter()
    db = load_cellphonedb_database(database, strict_complexes=True)
    if args.profile:
        print(f"[profile] database/dataset loading: {time.perf_counter() - stage:.3f}s", flush=True)
    prepared_dir = out / "preprocessed"
    if resume:
        required = [prepared_dir / "database_gene_expression.npz",
                    prepared_dir / "database_gene_ids.json", prepared_dir / "cell_ids.json",
                    prepared_dir / "expression_coverage.json"]
        missing = [str(p) for p in required if not p.is_file()]
        if missing:
            raise FileNotFoundError(f"Cannot resume without saved preprocessing artifacts: {missing}")
        cell_ids = json.loads((prepared_dir / "cell_ids.json").read_text(encoding="utf-8"))
        meta = load_metadata(metadata)
        absent = [str(cell) for cell in cell_ids if str(cell) not in meta.index]
        if absent:
            raise ValueError(f"Checkpoint cells are absent from metadata: {absent[:10]}")
        prep = ExpressionPreparation(
            sparse.load_npz(prepared_dir / "database_gene_expression.npz").tocsr(),
            tuple(json.loads((prepared_dir / "database_gene_ids.json").read_text(encoding="utf-8"))),
            meta.loc[cell_ids, "annotation"].astype(str).to_numpy(), tuple(cell_ids),
            json.loads((prepared_dir / "expression_coverage.json").read_text(encoding="utf-8")),
        )
        if args.profile:
            print("[profile] resuming from saved preprocessing artifacts", flush=True)
    else:
        prep = prepare_expression_from_raw(
            expression, metadata, db, prepared_dir, sparse_cache_dir=cache,
            chunk_rows=args.chunk_rows, target_sum=args.target_sum,
            expression_threshold=args.threshold_percent, max_cells=args.max_cells,
            max_genes=args.max_genes, target_gene_ids=target_gene_ids,
            random_seed=args.seed, profile=args.profile,
        )
    stage = time.perf_counter()
    summary_metadata = {"development_only_cell_subset": args.max_cells is not None,
                        "cell_limit": args.max_cells,
                        "development_only_gene_subset": args.max_genes is not None or gene_list_path is not None,
                        "gene_limit": args.max_genes,
                        "development_only_targeted_gene_list": gene_list_path is not None,
                        "target_gene_list_path": str(gene_list_path) if gene_list_path else None,
                        "development_only_selected_interaction_list": interaction_list_path is not None,
                        "interaction_list_path": str(interaction_list_path) if interaction_list_path else None}
    result = run_interaction_analysis_bounded(
        prep, db, output_dir=out, database_file=database / "cellphone.db",
        expression_threshold=args.threshold_percent, permutations=args.permutations,
        random_seed=args.seed, max_interactions=args.max_interactions,
        interaction_ids=interaction_ids, batch_size=args.result_batch_size,
        checkpoint_interval=args.checkpoint_interval, summary_metadata=summary_metadata,
        profile=args.profile,
    )
    if args.profile:
        print(f"[profile] bounded interaction analysis and output: {time.perf_counter() - stage:.3f}s total", flush=True)


if __name__ == "__main__":
    main()
