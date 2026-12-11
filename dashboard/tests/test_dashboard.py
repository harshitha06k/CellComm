from pathlib import Path

import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest

from dashboard import app as dashboard_app
from dashboard import data_access


APP = Path(__file__).resolve().parents[1] / "app.py"


def test_full_results_load_without_raw_matrix():
    paths = data_access.analysis_artifacts()
    assert paths["analysis_summary"].is_file()
    summary = data_access.read_json(paths["analysis_summary"])
    assert summary.get("database_version") == "v2.0.0"
    assert summary.get("permutations") == 1000
    assert summary.get("random_seed") == 42
    assert summary.get("development_only_selected_interaction_list") is False
    assert summary.get("development_only_cell_subset") is False
    assert summary.get("development_only_gene_subset") is False
    scores = data_access.read_csv(paths["interaction_scores"])
    assert len(scores) == 1_429_504
    assert int(scores.adjusted_p_value.lt(.05).sum()) == 28_143
    sig = scores.loc[scores.adjusted_p_value.lt(.05), ["ligand", "receptor"]].drop_duplicates()
    assert len(sig) == 475
    counts = data_access.load_cell_type_counts()
    assert not counts.empty
    assert int(counts.cells.sum()) == 64_734
    assert counts.cell_type.nunique() == 32
    assert data_access.load_model_results().architecture.nunique() == 6
    plots = data_access.original_plot_paths()
    assert len(plots) == 18
    assert all(path.is_file() for path in plots)


def test_gene_symbol_mapping_is_exact_and_marks_ambiguity():
    mappings = data_access.load_gene_symbol_mappings()
    assert data_access.resolve_partner_symbol("P14174", "ENSG00000240972", mappings)["label"] == "MIF (P14174)"
    assert data_access.resolve_partner_symbol("P04233", "ENSG00000019582", mappings)["label"] == "CD74 (P04233)"
    # Ambiguous UniProt without Ensembl disambiguation must stay explicitly flagged.
    amb_no_ens = data_access.resolve_partner_symbol("P16619", None, mappings)
    assert amb_no_ens["status"] == "ambiguous"
    assert "[ambiguous]" in amb_no_ens["label"]
    # With row-specific Ensembl ID, P16619 resolves unambiguously to CCL3L1.
    resolved = data_access.resolve_partner_symbol("P16619", "ENSG00000276085", mappings)
    assert resolved["label"] == "CCL3L1 (P16619)"
    # Named complexes stay complex; unknown IDs never invent gene names.
    assert data_access.resolve_partner_symbol("IL27 receptor", None, mappings)["status"] == "complex"
    assert data_access.resolve_partner_symbol("UNKNOWN_XYZ", None, mappings)["label"] == "UNKNOWN_XYZ [unmapped]"


def test_compartment_metadata_joins_use_aligned_cell_ids():
    comp_counts = data_access.load_compartment_counts()
    assert not comp_counts.empty
    assert int(comp_counts.cells.sum()) == 64_734
    by_loc = dict(zip(comp_counts.location, comp_counts.cells))
    assert by_loc == {"Decidua": 36_186, "Placenta": 18_547, "Blood": 10_001}

    ct_comp = data_access.load_cell_type_compartments()
    assert len(ct_comp) == 32
    assert int(ct_comp.cells.sum()) == 64_734
    assert set(ct_comp.primary_compartment).issubset({"Decidua", "Placenta", "Blood"})


def test_static_biological_figures_exist_and_are_nonempty():
    expected = {
        "pipeline_coverage.png",
        "sender_receiver_heatmap.png",
        "cell_type_hubs.png",
        "compartment_crosstalk.png",
        "ligand_receptor_dotplot.png",
        "top_ligand_receptor_pairs.png",
    }
    figs = data_access.biological_figure_paths()
    names = {p.name for p in figs}
    assert expected.issubset(names)
    assert all(p.stat().st_size > 10_000 for p in figs)


@pytest.mark.parametrize("page", [
    "Overview", "Cell Explorer", "Ligand-Receptor Explorer", "Communication Network",
    "Model Comparison", "Explainability", "Reports",
])
def test_dashboard_page_renders_with_saved_full_outputs(page):
    app = AppTest.from_file(APP, default_timeout=60).run(timeout=90)
    assert not app.exception
    app.selectbox(key="page_navigation").set_value(page).run(timeout=90)
    assert not app.exception
    assert app.selectbox(key="page_navigation").value == page


def test_all_visualizations_build_from_real_saved_results():
    paths = data_access.analysis_artifacts()
    summary = data_access.read_json(paths["analysis_summary"])
    coverage = pd.read_csv(paths["interaction_coverage"])
    # Real top-ranked full-run records keep unit checks small and preserve provenance.
    scores = pd.read_csv(paths["significant_interactions"], nrows=5_000)
    expression = pd.read_csv(paths["expression_summary"], nrows=10_000)
    mappings = data_access.load_gene_symbol_mappings()
    ct_comp = data_access.load_cell_type_compartments()

    assert dashboard_app.build_coverage_chart(summary, coverage, scores) is not None
    assert dashboard_app.build_network_figure(scores, mappings=mappings, cell_type_compartments=ct_comp) is not None
    assert dashboard_app.build_sender_receiver_heatmap(scores, metric="Significant interaction count") is not None
    assert dashboard_app.build_sender_receiver_heatmap(scores, metric="Mean expression score") is not None
    assert dashboard_app.build_sender_receiver_heatmap(scores, metric="-log10(min q)") is not None
    assert dashboard_app.build_compartment_matrix(scores, ct_comp) is not None
    assert dashboard_app.build_lr_dotplot(scores, mappings) is not None
    assert dashboard_app.build_lr_significance_heatmap(scores, mappings=mappings) is not None
    genes = expression.gene_id.dropna().astype(str).drop_duplicates().head(5).tolist()
    assert dashboard_app.build_heatmap(expression, genes) is not None
    sample_contrib = pd.DataFrame([
        {"side": "Ligand", "gene_id": "MIF", "mean_expression": 1.2, "percent_expressing": 55.0},
        {"side": "Receptor", "gene_id": "CD74", "mean_expression": 2.4, "percent_expressing": 80.0},
    ])
    assert dashboard_app.build_subunit_chart(sample_contrib) is not None
