"""Read-only Streamlit dashboard for saved CellComm-AI analysis outputs."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))
from dashboard import data_access as data  # noqa: E402

PAGES = ["Overview", "Cell Explorer", "Ligand-Receptor Explorer", "Communication Network",
         "Model Comparison", "Explainability", "Reports"]
PALETTE = {"ink": "#18324B", "teal": "#167D83", "blue": "#4D78A8",
           "coral": "#D47764", "gold": "#D4A64A", "muted": "#65798B"}
COMPARTMENT_COLORS = {"Decidua": "#167D83", "Placenta": "#4D78A8", "Blood": "#D47764"}

# Verified historical notebook configurations recorded in docs/PROJECT_AUDIT.md.
HISTORICAL_NOTEBOOK_CONFIGS = pd.DataFrame([
    {"architecture": "LeNet", "cnn_class": "LeNet1D", "seed": 123, "top_genes": 150, "max_cells": 2000, "pair_draws_per_group": 300, "note": "Standard historical proxy run"},
    {"architecture": "AlexNet", "cnn_class": "AlexNet1D", "seed": 7, "top_genes": 300, "max_cells": 25000, "pair_draws_per_group": 300, "note": "Largest cell subsample"},
    {"architecture": "VGGNet", "cnn_class": "VGGNet1D", "seed": 256, "top_genes": 250, "max_cells": 2800, "pair_draws_per_group": 300, "note": "CNN collapsed to all-positive (TN=0, FP=280, FN=0, TP=279)"},
    {"architecture": "ZFNet", "cnn_class": "ZFNet1D", "seed": 42, "top_genes": 200, "max_cells": 3000, "pair_draws_per_group": 300, "note": "Highest proxy F1 (0.7582)"},
    {"architecture": "GoogLeNet", "cnn_class": "GoogLeNet1D", "seed": 99, "top_genes": 100, "max_cells": 1500, "pair_draws_per_group": "150 (overridden to 300)", "note": "Smallest gene/cell config"},
    {"architecture": "ResNet", "cnn_class": "ResNet1D", "seed": 13, "top_genes": 175, "max_cells": 1800, "pair_draws_per_group": 300, "note": "Residual 1D CNN"},
])


def load_run_data() -> dict[str, Any]:
    """Load saved outputs only; category-encoded CSV reads keep memory bounded."""
    paths = data.analysis_artifacts()
    return {
        "paths": paths,
        "summary": data.read_json(paths["analysis_summary"]),
        "expression_coverage": data.read_json(paths["expression_coverage"]),
        "scores": data.read_csv(paths["interaction_scores"]),
        "coverage": data.read_csv(paths["interaction_coverage"]),
        "expression": data.read_csv(paths["expression_summary"]),
        "cell_counts": data.load_cell_type_counts(),
        "compartment_counts": data.load_compartment_counts(),
        "cell_type_compartments": data.load_cell_type_compartments(),
        "gene_mappings": data.load_gene_symbol_mappings(),
        "models": data.load_model_results(),
        "inventory": data.load_project_inventory(),
        "analysis_config": data.read_json(paths["analysis_config"]),
    }


@st.cache_resource(show_spinner="Loading saved full-analysis outputs...")
def cached_run_data() -> dict[str, Any]:
    # Shared read-only tables avoid the large deep copies made by cache_data.
    return load_run_data()


def _metric_card(label: str, value: object, detail: str = "") -> None:
    st.metric(label, value, help=detail or None)


def _text_options(series: pd.Series) -> list[str]:
    """Get selector choices without casting every row of a large categorical column."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        return sorted(str(value) for value in series.cat.categories)
    return sorted(series.dropna().astype(str).unique().tolist())


def _observed_text_options(series: pd.Series) -> list[str]:
    """Choices represented in a filtered categorical series (drop unused categories)."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        return sorted(str(value) for value in series.cat.remove_unused_categories().cat.categories)
    return _text_options(series)


def _label_with_symbol(partner: object, ensembl_ids: object, mappings: dict[str, Any]) -> str:
    return data.resolve_partner_symbol(partner, ensembl_ids, mappings)["label"]


def _attach_readable_pairs(frame: pd.DataFrame, mappings: dict[str, Any]) -> pd.DataFrame:
    """Attach readable ligand/receptor labels using verified gene mappings only."""
    if frame.empty:
        return frame
    out = frame.copy()
    keys = out[["ligand", "receptor", "ligand_genes", "receptor_genes"]].drop_duplicates()
    l_map: dict[tuple[str, str], str] = {}
    r_map: dict[tuple[str, str], str] = {}
    for row in keys.itertuples(index=False):
        lk = (str(row.ligand), str(row.ligand_genes))
        rk = (str(row.receptor), str(row.receptor_genes))
        if lk not in l_map:
            l_map[lk] = _label_with_symbol(row.ligand, row.ligand_genes, mappings)
        if rk not in r_map:
            r_map[rk] = _label_with_symbol(row.receptor, row.receptor_genes, mappings)
    out["ligand_label"] = [l_map[(str(l), str(lg))] for l, lg in zip(out["ligand"], out["ligand_genes"])]
    out["receptor_label"] = [r_map[(str(r), str(rg))] for r, rg in zip(out["receptor"], out["receptor_genes"])]
    out["pair_label"] = out["ligand_label"] + " -> " + out["receptor_label"]
    return out


def build_coverage_chart(summary: dict[str, Any], coverage: pd.DataFrame, scores: pd.DataFrame) -> go.Figure | None:
    """Visualize database interaction coverage separately from directed pair-row counts."""
    if not summary:
        return None
    total_db = int(summary.get("interactions", 0))
    mapped = int(summary.get("both_partners_mapped", 0))
    if not coverage.empty and {"both_partners_mapped", "direction_resolvable"}.issubset(coverage.columns):
        eligible = int((coverage["both_partners_mapped"].astype(bool) & coverage["direction_resolvable"].astype(bool)).sum())
    else:
        eligible = mapped
    active_lr = int(summary.get("interactions_passing_expression_threshold", 0))

    tested_rows = int(scores["empirical_p_value"].notna().sum()) if not scores.empty and "empirical_p_value" in scores.columns else 0
    sig_05 = int(summary.get("statistically_significant_interaction_cell_type_pairs", 0))
    if not scores.empty and "adjusted_p_value" in scores.columns:
        sig_01 = int(pd.to_numeric(scores["adjusted_p_value"], errors="coerce").lt(0.01).sum())
    else:
        sig_01 = 0

    fig = go.Figure()
    fig.add_trace(go.Bar(
        name="Curated interaction records (unique IDs)",
        y=["Active >=10% gate (unique pairs)", "Mapped & direction-resolvable", "Both partners mapped", "Curated CellPhoneDB v2.0.0"],
        x=[active_lr, eligible, mapped, total_db],
        orientation="h",
        marker_color=[PALETTE["coral"], PALETTE["teal"], PALETTE["blue"], PALETTE["ink"]],
        text=[f"{v:,} interactions" for v in (active_lr, eligible, mapped, total_db)],
        textposition="auto",
        xaxis="x",
        yaxis="y",
    ))
    fig.add_trace(go.Bar(
        name="Directed sender-receiver rows (interaction x 1,024 cell pairs)",
        y=["Significant BH-FDR < 0.01", "Significant BH-FDR < 0.05", "Tested directed rows (>=10% gate)"],
        x=[sig_01, sig_05, tested_rows],
        orientation="h",
        marker_color=[PALETTE["gold"], PALETTE["coral"], PALETTE["teal"]],
        text=[f"{v:,} rows" for v in (sig_01, sig_05, tested_rows)],
        textposition="auto",
        xaxis="x2",
        yaxis="y2",
    ))
    fig.update_layout(
        title="Analysis Coverage by Unit (Interaction Records vs. Directed Cell-Pair Rows)",
        height=430,
        showlegend=False,
        xaxis=dict(domain=[0.0, 0.45], title="Unique database interactions"),
        yaxis=dict(domain=[0.0, 1.0]),
        xaxis2=dict(domain=[0.57, 1.0], title="Directed interaction x cell-pair rows", anchor="y2"),
        yaxis2=dict(domain=[0.0, 1.0], anchor="x2"),
        margin=dict(l=20, r=20, t=55, b=40),
    )
    return fig


def build_heatmap(expression: pd.DataFrame, genes: list[str] | None = None,
                  *, mapped_only: bool = False) -> go.Figure | None:
    """Cell-type by gene mean expression heatmap, restricted before pivoting."""
    if expression.empty:
        return None
    source = expression.loc[expression.mapping_status.eq("mapped")] if mapped_only else expression
    if source.empty:
        return None
    if genes:
        frame = source.loc[source.gene_id.isin(genes), ["gene_id", "cell_type", "mean_expression"]]
    else:
        mapped_subset = expression.loc[expression.mapping_status.eq("mapped")]
        ranking_pool = mapped_subset if not mapped_subset.empty else source
        top = (ranking_pool.groupby("gene_id", observed=True).mean_expression.mean()
               .nlargest(20).index.astype(str).tolist())
        frame = ranking_pool.loc[ranking_pool.gene_id.isin(top), ["gene_id", "cell_type", "mean_expression"]]
    if frame.empty:
        return None
    pivot = frame.pivot_table(index="gene_id", columns="cell_type", values="mean_expression",
                              aggfunc="mean", observed=True)
    fig = px.imshow(pivot, aspect="auto", color_continuous_scale="Tealrose",
                    labels={"x": "Cell type (annotation)", "y": "Gene", "color": "Mean expression"})
    fig.update_layout(height=max(400, min(800, 28 * len(pivot) + 180)),
                      margin=dict(l=10, r=10, t=35, b=10))
    return fig


def build_sender_receiver_heatmap(scores: pd.DataFrame, metric: str = "Significant interaction count") -> go.Figure | None:
    """32x32 sender-by-receiver matrix using count, mean score, or -log10(min q)."""
    if scores.empty:
        return None
    tested = scores.loc[pd.to_numeric(scores.adjusted_p_value, errors="coerce").notna(),
                        ["sender_cell_type", "receiver_cell_type", "interaction_expression_score",
                         "adjusted_p_value", "database_interaction_id"]].copy()
    if tested.empty:
        return None
    tested["adjusted_p_value"] = pd.to_numeric(tested["adjusted_p_value"], errors="coerce")
    tested["interaction_expression_score"] = pd.to_numeric(tested["interaction_expression_score"], errors="coerce")

    if metric == "Significant interaction count":
        sig = tested.loc[tested["adjusted_p_value"].lt(0.05)]
        if sig.empty:
            return None
        matrix = sig.pivot_table(index="sender_cell_type", columns="receiver_cell_type",
                                 values="database_interaction_id", aggfunc="count", fill_value=0, observed=True)
        color_label, scale = "Significant pairs (q < 0.05)", "Viridis"
        title = "Sender vs. receiver significant interaction counts (BH-FDR < 0.05)"
    elif metric == "Mean expression score":
        matrix = tested.pivot_table(index="sender_cell_type", columns="receiver_cell_type",
                                    values="interaction_expression_score", aggfunc="mean", observed=True)
        color_label, scale = "Mean score", "Tealrose"
        title = "Sender vs. receiver mean interaction expression score"
    else:
        tested["strength"] = -np.log10(tested["adjusted_p_value"].clip(lower=1e-300))
        matrix = tested.pivot_table(index="sender_cell_type", columns="receiver_cell_type",
                                    values="strength", aggfunc="max", observed=True)
        color_label, scale = "-log10(min q)", "Magma"
        title = "Sender vs. receiver -log10(min adjusted p) [saturates at 1,000-perm floor]"

    fig = px.imshow(matrix, aspect="auto", color_continuous_scale=scale,
                    labels={"x": "Receiver cell type", "y": "Sender cell type", "color": color_label})
    fig.update_layout(title=title, height=680, margin=dict(l=20, r=20, t=55, b=20))
    return fig


def build_compartment_matrix(scores: pd.DataFrame, cell_type_compartments: pd.DataFrame) -> go.Figure | None:
    """Aggregate filtered significant interactions by modal Decidua/Placenta/Blood location."""
    if scores.empty or cell_type_compartments.empty:
        return None
    loc_map = dict(zip(cell_type_compartments["cell_type"].astype(str),
                       cell_type_compartments["primary_compartment"].astype(str)))
    work = scores.loc[:, ["sender_cell_type", "receiver_cell_type", "interaction_expression_score"]].copy()
    work["sender_loc"] = work["sender_cell_type"].astype(str).map(loc_map)
    work["receiver_loc"] = work["receiver_cell_type"].astype(str).map(loc_map)
    work = work.dropna(subset=["sender_loc", "receiver_loc"])
    if work.empty:
        return None
    order = ["Decidua", "Placenta", "Blood"]
    counts = (work.groupby(["sender_loc", "receiver_loc"], as_index=False)
              .agg(pair_count=("interaction_expression_score", "count"),
                   mean_score=("interaction_expression_score", "mean")))
    mat = counts.pivot(index="sender_loc", columns="receiver_loc", values="pair_count").reindex(index=order, columns=order).fillna(0)
    score_mat = counts.pivot(index="sender_loc", columns="receiver_loc", values="mean_score").reindex(index=order, columns=order)
    text = [[f"{int(mat.loc[r, c]):,} pairs<br>mean {score_mat.loc[r, c]:.2f}" if pd.notna(score_mat.loc[r, c]) else "0"
             for c in order] for r in order]
    fig = go.Figure(go.Heatmap(
        z=mat.values, x=order, y=order, text=text, texttemplate="%{text}",
        colorscale="Teal", colorbar=dict(title="Directed pairs"),
        hovertemplate="Sender compartment: %{y}<br>Receiver compartment: %{x}<br>%{text}<extra></extra>",
    ))
    fig.update_layout(
        title="Compartment-level crosstalk (mapped via each cell type's modal location)",
        xaxis_title="Receiver primary compartment",
        yaxis_title="Sender primary compartment",
        height=420,
        margin=dict(l=20, r=20, t=55, b=30),
    )
    return fig


def build_lr_dotplot(scores: pd.DataFrame, mappings: dict[str, Any], *,
                     max_lr_pairs: int = 15, max_cell_pairs: int = 20) -> go.Figure | None:
    """CellPhoneDB-style dot plot: color = mean score, size = -log10(adjusted p)."""
    if scores.empty:
        return None
    tested = scores.loc[pd.to_numeric(scores["adjusted_p_value"], errors="coerce").notna(),
                        ["sender_cell_type", "receiver_cell_type", "ligand", "receptor",
                         "ligand_genes", "receptor_genes", "interaction_expression_score",
                         "adjusted_p_value", "database_interaction_id"]].copy()
    if tested.empty:
        return None
    tested["adjusted_p_value"] = pd.to_numeric(tested["adjusted_p_value"], errors="coerce")
    tested["interaction_expression_score"] = pd.to_numeric(tested["interaction_expression_score"], errors="coerce")
    tested = _attach_readable_pairs(tested, mappings)
    tested["cell_pair"] = tested["sender_cell_type"].astype(str) + " -> " + tested["receiver_cell_type"].astype(str)

    # Rank LR pairs by prevalence among significant rows, breaking ties by peak score.
    lr_rank = (tested.groupby("pair_label", observed=True)
               .agg(sig_n=("adjusted_p_value", lambda s: int((s < 0.05).sum())),
                    peak=("interaction_expression_score", "max"))
               .sort_values(["sig_n", "peak"], ascending=[False, False]))
    top_lrs = lr_rank.head(max_lr_pairs).index.tolist()
    sub = tested.loc[tested["pair_label"].isin(top_lrs)].copy()

    cp_rank = (sub.groupby("cell_pair", observed=True)
               .agg(sig_n=("adjusted_p_value", lambda s: int((s < 0.05).sum())),
                    mean_score=("interaction_expression_score", "mean"))
               .sort_values(["sig_n", "mean_score"], ascending=[False, False]))
    top_cps = cp_rank.head(max_cell_pairs).index.tolist()
    sub = sub.loc[sub["cell_pair"].isin(top_cps)].copy()
    if sub.empty:
        return None

    sub["neg_log10_q"] = -np.log10(sub["adjusted_p_value"].clip(lower=1e-300))
    # Aggregate safely in case multiple DB IDs share a readable label.
    agg = (sub.groupby(["pair_label", "cell_pair"], as_index=False)
           .agg(score=("interaction_expression_score", "mean"),
                neg_log10_q=("neg_log10_q", "max"),
                min_q=("adjusted_p_value", "min")))
    agg["marker_size"] = 6.0 + 5.5 * agg["neg_log10_q"].clip(upper=4.0)

    fig = go.Figure(go.Scatter(
        x=agg["pair_label"],
        y=agg["cell_pair"],
        mode="markers",
        marker=dict(
            size=agg["marker_size"],
            color=agg["score"],
            colorscale="YlOrRd",
            showscale=True,
            colorbar=dict(title="Expression score"),
            line=dict(width=0.6, color="#18324B"),
        ),
        customdata=np.stack([agg["score"], agg["min_q"], agg["neg_log10_q"]], axis=-1),
        hovertemplate=(
            "<b>%{x}</b><br>%{y}<br>Expression score: %{customdata[0]:.3f}"
            "<br>Adjusted p (q): %{customdata[1]:.4g}<br>-log10(q): %{customdata[2]:.2f}<extra></extra>"
        ),
    ))
    fig.update_layout(
        title=f"Top {len(top_lrs)} ligand-receptor pairs across top {len(top_cps)} directed cell-type pairs",
        xaxis_title="Ligand -> Receptor (color = expression score; size = -log10(q))",
        yaxis_title="Sender -> Receiver cell type",
        xaxis=dict(tickangle=-35, categoryorder="array", categoryarray=top_lrs),
        yaxis=dict(categoryorder="array", categoryarray=list(reversed(top_cps))),
        height=max(500, 26 * len(top_cps) + 220),
        margin=dict(l=20, r=20, t=55, b=130),
    )
    return fig


def build_lr_significance_heatmap(scores: pd.DataFrame, max_pairs: int = 25,
                                  mappings: dict[str, Any] | None = None) -> go.Figure | None:
    """Backward-compatible wrapper returning the readable CellPhoneDB-style dot plot."""
    if mappings is None:
        mappings = data.load_gene_symbol_mappings()
    return build_lr_dotplot(scores, mappings, max_lr_pairs=min(max_pairs, 20), max_cell_pairs=20)


def build_network_figure(frame: pd.DataFrame, *, top_n_edges: int = 40,
                         mappings: dict[str, Any] | None = None,
                         cell_type_compartments: pd.DataFrame | None = None) -> go.Figure | None:
    """Weighted directed intercellular network (excludes self-loops from arrow clutter)."""
    if frame.empty:
        return None
    if mappings is None:
        mappings = data.load_gene_symbol_mappings()
    work = frame.loc[frame["sender_cell_type"].astype(str) != frame["receiver_cell_type"].astype(str)].copy()
    if work.empty:
        return None
    work = _attach_readable_pairs(work, mappings)
    edge_table = (work.groupby(["sender_cell_type", "receiver_cell_type"], observed=True, as_index=False)
                  .agg(mean_score=("interaction_expression_score", "mean"),
                       min_q=("adjusted_p_value", "min"),
                       interactions=("database_interaction_id", "nunique"),
                       top_pairs=("pair_label", lambda x: "<br>".join(x.value_counts().head(4).index.tolist()))))
    edge_table = edge_table.sort_values(["interactions", "mean_score"], ascending=[False, False]).head(top_n_edges)
    nodes = sorted(set(edge_table.sender_cell_type.astype(str)) | set(edge_table.receiver_cell_type.astype(str)))
    if not nodes:
        return None

    loc_map = {}
    if cell_type_compartments is not None and not cell_type_compartments.empty:
        loc_map = dict(zip(cell_type_compartments["cell_type"].astype(str),
                           cell_type_compartments["primary_compartment"].astype(str)))

    angles = np.linspace(0, 2 * np.pi, len(nodes), endpoint=False)
    positions = {node: (float(np.cos(a)), float(np.sin(a))) for node, a in zip(nodes, angles)}

    fig = go.Figure()
    max_cnt = max(float(edge_table["interactions"].max()), 1.0)
    mx: list[float] = []
    my: list[float] = []
    hover: list[str] = []
    annotations = []

    for row in edge_table.itertuples(index=False):
        sender, receiver = str(row.sender_cell_type), str(row.receiver_cell_type)
        x1, y1 = positions[sender]
        x2, y2 = positions[receiver]
        # Slight perpendicular offset separates opposite-direction edges (A->B vs B->A).
        dx, dy = x2 - x1, y2 - y1
        dist = max(float(np.hypot(dx, dy)), 1e-6)
        nx, ny = -dy / dist * 0.03, dx / dist * 0.03
        sx1, sy1 = x1 + dx * 0.08 + nx, y1 + dy * 0.08 + ny
        sx2, sy2 = x2 - dx * 0.08 + nx, y2 - dy * 0.08 + ny
        weight = 1.0 + 3.5 * (float(row.interactions) / max_cnt)
        alpha = 0.25 + 0.55 * (float(row.interactions) / max_cnt)
        fig.add_trace(go.Scatter(
            x=[sx1, sx2], y=[sy1, sy2], mode="lines", hoverinfo="skip", showlegend=False,
            line=dict(color=f"rgba(22,125,131,{alpha:.2f})", width=weight),
        ))
        mx.append((sx1 + sx2) / 2.0)
        my.append((sy1 + sy2) / 2.0)
        hover.append(
            f"<b>{sender} -> {receiver}</b>"
            f"<br>Filtered interactions: {row.interactions:,}"
            f"<br>Mean expression score: {row.mean_score:.3f}"
            f"<br>Min adjusted p: {row.min_q:.4g}"
            f"<br>Leading pairs:<br>{row.top_pairs}"
        )
        annotations.append(dict(
            x=sx2, y=sy2, ax=sx1, ay=sy1, xref="x", yref="y", axref="x", ayref="y",
            showarrow=True, arrowhead=2, arrowsize=0.9, arrowwidth=max(1.0, weight * 0.5),
            arrowcolor=f"rgba(22,125,131,{min(0.85, alpha + 0.1):.2f})",
        ))

    fig.add_trace(go.Scatter(
        x=mx, y=my, mode="markers",
        marker=dict(size=8, color=PALETTE["coral"], opacity=0.85),
        text=hover, hovertemplate="%{text}<extra></extra>", name="Edge midpoint (hover)",
    ))
    node_colors = [COMPARTMENT_COLORS.get(loc_map.get(n, ""), PALETTE["blue"]) for n in nodes]
    node_text = [f"{n} ({loc_map[n]})" if n in loc_map else n for n in nodes]
    fig.add_trace(go.Scatter(
        x=[positions[n][0] for n in nodes],
        y=[positions[n][1] for n in nodes],
        mode="markers+text",
        text=nodes,
        textposition="top center",
        customdata=node_text,
        hovertemplate="%{customdata}<extra>Cell type</extra>",
        name="Cell types",
        marker=dict(size=18, color=node_colors, line=dict(color="white", width=1.5)),
    ))
    fig.update_layout(
        height=660, showlegend=True,
        xaxis=dict(visible=False, range=[-1.25, 1.25]),
        yaxis=dict(visible=False, range=[-1.25, 1.25]),
        margin=dict(l=20, r=20, t=55, b=20),
        annotations=annotations,
        title=f"Top {len(edge_table)} intercellular directed edges (self-loops summarized separately)",
    )
    return fig


def build_subunit_chart(contributions: pd.DataFrame, threshold_percent: float = 10.0) -> go.Figure | None:
    """Bar chart comparing subunit mean expression and % expressing against the 10% gate."""
    if contributions.empty:
        return None
    df = contributions.copy()
    df["label"] = df["side"].astype(str) + ": " + df["gene_id"].astype(str)
    fig = go.Figure()
    fig.add_trace(go.Bar(
        name="Mean expression (log1p CPM)",
        x=df["label"], y=df["mean_expression"],
        marker_color=[PALETTE["teal"] if s == "Ligand" else PALETTE["blue"] for s in df["side"]],
        yaxis="y",
        offsetgroup=0,
    ))
    fig.add_trace(go.Bar(
        name="% Cells expressing",
        x=df["label"], y=df["percent_expressing"],
        marker_color=PALETTE["gold"],
        yaxis="y2",
        offsetgroup=1,
    ))
    fig.add_hline(y=threshold_percent, line_dash="dash", line_color=PALETTE["coral"],
                  yref="y2", annotation_text=f"{threshold_percent:.0f}% gate", annotation_position="top right")
    fig.update_layout(
        title="Subunit expression vs. 10% detection gate (complex takes minimum subunit)",
        barmode="group",
        yaxis=dict(title="Mean normalized expression"),
        yaxis2=dict(title="% Expressing", overlaying="y", side="right", range=[0, 105]),
        height=400,
        margin=dict(l=20, r=20, t=55, b=40),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0.0),
    )
    return fig


def render_overview(run: dict[str, Any]) -> None:
    st.title("Maternal-Fetal Interface | CellComm-AI")
    st.caption("Full-dataset CellPhoneDB v2.0.0-inspired analysis - read-only saved results")
    summary, cov = run["summary"], run["expression_coverage"]
    if not summary:
        st.warning("Full analysis summary is unavailable.")
        return
    cells = cov.get("expression_cells", run["inventory"].get("project_cells", "-"))
    genes = cov.get("expression_gene_rows", run["inventory"].get("project_gene_rows", "-"))
    types = cov.get("cell_types", run["inventory"].get("project_cell_types", "-"))
    st.success(f"FULL DATASET - {cells:,} cells - {summary.get('permutations', 0):,} permutations - seed {summary.get('random_seed')}")

    a, b, c, d = st.columns(4)
    with a: _metric_card("Analyzed cells", f"{cells:,}" if isinstance(cells, int) else cells, "Strictly aligned to metadata")
    with b: _metric_card("Input genes", f"{genes:,}" if isinstance(genes, int) else genes, f"{cov.get('mapped_expression_gene_rows', '-')} mapped to CellPhoneDB v2 Ensembl IDs")
    with c: _metric_card("Annotated cell types", types, "Metadata annotation column")
    with d: _metric_card("Database", "CellPhoneDB v2.0.0", "1,396 curated interactions; 112 multi-subunit complexes")

    significant = int(summary.get("statistically_significant_interaction_cell_type_pairs", 0))
    q = pd.to_numeric(run["scores"].adjusted_p_value, errors="coerce")
    pair_count = int(run["scores"].loc[q.lt(0.05), ["ligand", "receptor"]].drop_duplicates().shape[0])
    m1, m2, m3, m4 = st.columns(4)
    with m1: _metric_card("Curated interactions", f"{summary.get('interactions', 0):,}", f"{summary.get('both_partners_mapped', 0):,} with both partners mapped")
    with m2: _metric_card("Active LR pairs (>=10% gate)", f"{summary.get('interactions_passing_expression_threshold', 0):,}", f"{pair_count:,} unique pairs with >=1 significant result")
    with m3: _metric_card("Directed rows (BH-FDR < 0.05)", f"{significant:,}", "Sender-receiver x interaction rows")
    with m4: _metric_card("Permutations / seed", f"{summary.get('permutations', 0):,}", f"Random seed {summary.get('random_seed')}")

    left, right = st.columns([1.45, 1.0])
    with left:
        cov_fig = build_coverage_chart(summary, run["coverage"], run["scores"])
        if cov_fig is not None:
            st.plotly_chart(cov_fig, use_container_width=True)
    with right:
        comp_counts = run["compartment_counts"]
        if not comp_counts.empty:
            fig_loc = px.bar(
                comp_counts, x="location", y="cells", color="location",
                color_discrete_map=COMPARTMENT_COLORS, text="cells",
                title="Cells across tissue compartments (location)",
            )
            fig_loc.update_traces(texttemplate="%{text:,}", textposition="outside")
            fig_loc.update_layout(showlegend=False, height=430, yaxis_title="Cells", xaxis_title="Compartment")
            st.plotly_chart(fig_loc, use_container_width=True)

    st.subheader("Top active ligand-receptor pairs (BH-FDR < 0.05)")
    sig_df = run["scores"].loc[q.lt(0.05), [
        "database_interaction_id", "ligand", "receptor", "ligand_genes", "receptor_genes",
        "sender_cell_type", "interaction_expression_score", "adjusted_p_value",
    ]]
    if not sig_df.empty:
        top_lr = (sig_df.groupby(["database_interaction_id", "ligand", "receptor", "ligand_genes", "receptor_genes"],
                                 observed=True, as_index=False)
                  .agg(significant_directed_pairs=("sender_cell_type", "count"),
                       mean_score=("interaction_expression_score", "mean"),
                       max_score=("interaction_expression_score", "max"),
                       min_adjusted_p=("adjusted_p_value", "min")))
        top_lr = _attach_readable_pairs(top_lr, run["gene_mappings"])
        top_lr = top_lr.sort_values(["significant_directed_pairs", "max_score"], ascending=[False, False]).head(15)
        st.dataframe(top_lr[["database_interaction_id", "ligand_label", "receptor_label",
                             "significant_directed_pairs", "mean_score", "max_score", "min_adjusted_p"]],
                     use_container_width=True, hide_index=True)

    st.info("Scope separation: the six historical ANN/CNN experiments classify same-Fetus vs. different-Fetus proxy labels and do not predict ligand-receptor communication.")
    st.warning("Scientific limitation: transcript-expression scores and permutation q-values are hypothesis-generating only. They do not prove protein abundance, physical binding, spatial proximity, or clinical predictions. With 1,000 permutations, 26,732 of 28,143 significant rows hit the permutation p-value floor (empirical p = 1/1001; q = 0.001632).")


def render_cell_explorer(run: dict[str, Any]) -> None:
    st.title("Cell Explorer")
    counts, expr = run["cell_counts"], run["expression"]
    comp_ct = run["cell_type_compartments"]

    if not comp_ct.empty:
        melted = comp_ct.melt(id_vars=["cell_type", "cells", "primary_compartment"],
                              value_vars=["Decidua", "Placenta", "Blood"],
                              var_name="location", value_name="compartment_cells")
        st.plotly_chart(px.bar(melted.sort_values("cells", ascending=False), x="cell_type", y="compartment_cells",
                               color="location", color_discrete_map=COMPARTMENT_COLORS,
                               title="Cells per annotation stacked by tissue compartment (64,734 aligned cells)"),
                        use_container_width=True)
    elif not counts.empty:
        st.plotly_chart(px.bar(counts, x="cell_type", y="cells", color="cells", color_continuous_scale="Teal",
                               title="Cells per annotation (all analyzed cells)"), use_container_width=True)
    else:
        st.warning("Saved cell IDs or metadata were unavailable; distribution cannot be displayed.")

    if expr.empty:
        st.warning("Expression summary CSV is unavailable.")
        return

    mapped_only = st.toggle("Filter to CellPhoneDB-mapped genes only (955 Ensembl genes)", value=True, key="cell_mapped_only")
    expr_pool = expr.loc[expr.mapping_status.eq("mapped")] if mapped_only else expr
    genes = _observed_text_options(expr_pool.gene_id)
    selected_gene = st.selectbox("Search gene identifier", genes, index=0 if genes else None, key="cell_gene")
    selected = expr_pool.loc[expr_pool.gene_id.eq(selected_gene)].copy() if selected_gene else pd.DataFrame()
    if not selected.empty:
        selected["mean_expression"] = pd.to_numeric(selected.mean_expression, errors="coerce")
        selected["percent_expressing"] = pd.to_numeric(selected.percent_expressing, errors="coerce")
        left, right = st.columns(2)
        with left:
            st.plotly_chart(px.bar(selected.sort_values("mean_expression", ascending=False),
                                   x="cell_type", y="mean_expression", color="mean_expression",
                                   color_continuous_scale="Teal", title=f"Mean expression - {selected_gene}"),
                            use_container_width=True)
        with right:
            st.plotly_chart(px.bar(selected.sort_values("percent_expressing", ascending=False),
                                   x="cell_type", y="percent_expressing", color="percent_expressing",
                                   color_continuous_scale="Blues", title="Cells expressing (%)"),
                            use_container_width=True)
        st.dataframe(selected[["cell_type", "gene_id", "ensembl_id", "mean_expression", "percent_expressing",
                               "passes_expression_threshold", "mapping_status"]],
                     use_container_width=True, hide_index=True)

    mapped_expr = expr.loc[expr.mapping_status.eq("mapped")]
    default_top = (mapped_expr.groupby("gene_id", observed=True).mean_expression.mean()
                   .nlargest(20).index.astype(str).tolist() if not mapped_expr.empty else genes[:20])
    default_top = [g for g in default_top if g in genes] or genes[:min(20, len(genes))]
    selected_genes = st.multiselect("Genes for expression heatmap (defaults to top 20 active CellPhoneDB genes)",
                                    genes, default=default_top, max_selections=50, key="cell_heatmap_genes")
    fig = build_heatmap(expr, selected_genes, mapped_only=mapped_only)
    if fig is not None:
        st.plotly_chart(fig, use_container_width=True)
        st.download_button("Export expression heatmap (HTML)", fig.to_html(full_html=True, include_plotlyjs="cdn"),
                           file_name="cell_type_expression_heatmap.html", mime="text/html")
    else:
        st.info("Select one or more genes to build the heatmap.")


def render_ligand_receptor(run: dict[str, Any]) -> None:
    st.title("Ligand-Receptor Explorer")
    scores, mappings = run["scores"], run["gene_mappings"]
    if scores.empty:
        st.warning("Full interaction score output is unavailable.")
        return
    st.caption("Verified gene symbols from CellPhoneDB v2.0.0 gene_input.csv are shown alongside original identifiers. Expression scores and p-values are descriptive, not proof of binding.")

    # Build readable selector labels for unique ligands/receptors cleanly.
    ligands_raw = _text_options(scores.ligand)
    receptors_raw = _text_options(scores.receptor)
    lig_disp = {val: data.resolve_partner_symbol(val, None, mappings)["label"] for val in ligands_raw}
    rec_disp = {val: data.resolve_partner_symbol(val, None, mappings)["label"] for val in receptors_raw}

    c1, c2 = st.columns(2)
    with c1:
        ligand = st.selectbox("Search/select ligand", ["All"] + ligands_raw,
                              format_func=lambda v: "All" if v == "All" else lig_disp.get(v, v), key="lr_ligand")
    with c2:
        receptor = st.selectbox("Search/select receptor", ["All"] + receptors_raw,
                                format_func=lambda v: "All" if v == "All" else rec_disp.get(v, v), key="lr_receptor")
    c3, c4 = st.columns(2)
    with c3: sender = st.selectbox("Sender cell type", ["All"] + _text_options(scores.sender_cell_type), key="lr_sender")
    with c4: receiver = st.selectbox("Receiver cell type", ["All"] + _text_options(scores.receiver_cell_type), key="lr_receiver")
    f1, f2, f3 = st.columns([1.2, 1.0, 0.8])
    with f1: qmax = st.slider("Maximum adjusted p-value", 0.0, 1.0, 1.0, 0.01, key="lr_q")
    with f2: state = st.selectbox("Result state", ["All", "Evaluated", "Unavailable", "Below threshold"], key="lr_state")
    with f3: sig_only = st.checkbox("Significant only (q < 0.05)", value=False, key="lr_sig_only")

    mask = pd.Series(True, index=scores.index)
    if ligand != "All": mask &= scores.ligand.eq(ligand)
    if receptor != "All": mask &= scores.receptor.eq(receptor)
    if sender != "All": mask &= scores.sender_cell_type.eq(sender)
    if receiver != "All": mask &= scores.receiver_cell_type.eq(receiver)
    q = pd.to_numeric(scores.adjusted_p_value, errors="coerce")
    if sig_only:
        mask &= q.lt(0.05)
    elif qmax < 1.0:
        mask &= q.le(qmax)
    if state == "Evaluated": mask &= scores.empirical_p_value.notna()
    elif state == "Unavailable": mask &= scores.status.eq("unavailable_or_ambiguous")
    elif state == "Below threshold": mask &= scores.status.eq("below_expression_threshold")

    filtered = scores.loc[mask]
    st.caption(f"{len(filtered):,} directed rows - {filtered.database_interaction_id.nunique():,} database records")
    if filtered.empty:
        st.info("No records match these filters.")
        return

    selected_id = st.selectbox("Interaction detail", _observed_text_options(filtered.database_interaction_id), key="lr_interaction_id")
    selected = _attach_readable_pairs(filtered.loc[filtered.database_interaction_id.eq(selected_id)], mappings)
    rep = selected.iloc[0]
    if str(rep.status) == "unavailable_or_ambiguous":
        st.warning("Unavailable or direction-ambiguous mapping (38 missing-subunit + 358 direction-ambiguous curated records). Null values are not zero-expression biological negatives.")
    elif str(rep.status) == "below_expression_threshold":
        st.info("Below the configured 10% expression threshold; distinct from unavailable mapping.")
    lcol, rcol = st.columns(2)
    with lcol:
        st.markdown(f"**Ligand:** {rep.ligand_label}")
        st.write("Subunits:", data.format_subunit_symbols(rep.ligand_subunits, rep.ligand_genes, mappings))
        st.write("Mapped Ensembl genes:", rep.ligand_genes if pd.notna(rep.ligand_genes) else "Unavailable")
    with rcol:
        st.markdown(f"**Receptor:** {rep.receptor_label}")
        st.write("Subunits:", data.format_subunit_symbols(rep.receptor_subunits, rep.receptor_genes, mappings))
        st.write("Mapped Ensembl genes:", rep.receptor_genes if pd.notna(rep.receptor_genes) else "Unavailable")

    columns = ["sender_cell_type", "receiver_cell_type", "ligand_label", "receptor_label",
               "ligand_expression", "receptor_expression", "ligand_percent_expressing",
               "receptor_percent_expressing", "interaction_expression_score",
               "empirical_p_value", "adjusted_p_value", "status"]
    st.dataframe(selected[columns].sort_values(["adjusted_p_value", "interaction_expression_score"],
                                               na_position="last", ascending=[True, False]),
                 use_container_width=True, hide_index=True)

    limit = min(len(filtered), 100_000)
    rows_to_export = st.slider("Filtered CSV export rows (bounded for memory)", 1, max(limit, 1), min(limit, 25_000), key="lr_export_rows")
    st.download_button("Download filtered interaction rows", filtered.head(rows_to_export).to_csv(index=False).encode("utf-8"),
                       file_name="filtered_interaction_scores.csv", mime="text/csv", key="lr_filtered_download")


def render_network(run: dict[str, Any]) -> None:
    st.title("Communication Network")
    st.warning("Directed edges summarize transcript-expression-based inferred relationships; they do not establish physical communication.")
    scores, mappings = run["scores"], run["gene_mappings"]
    if scores.empty:
        st.warning("Interaction score output is unavailable.")
        return

    ligands_raw = _text_options(scores.ligand)
    receptors_raw = _text_options(scores.receptor)
    lig_disp = {val: data.resolve_partner_symbol(val, None, mappings)["label"] for val in ligands_raw}
    rec_disp = {val: data.resolve_partner_symbol(val, None, mappings)["label"] for val in receptors_raw}

    a, b, c, d = st.columns(4)
    with a:
        ligand = st.selectbox("Edge ligand", ["All"] + ligands_raw,
                              format_func=lambda v: "All" if v == "All" else lig_disp.get(v, v), key="net_ligand")
    with b:
        receptor = st.selectbox("Edge receptor", ["All"] + receptors_raw,
                                format_func=lambda v: "All" if v == "All" else rec_disp.get(v, v), key="net_receptor")
    with c: qmax = st.slider("Maximum adjusted p-value", 0.0, 1.0, 0.05, 0.01, key="net_q")
    with d: top_n_edges = st.slider("Top intercellular edges", 10, 120, 40, 5, key="net_top_edges")

    tested = scores.loc[pd.to_numeric(scores.empirical_p_value, errors="coerce").notna()]
    q = pd.to_numeric(tested.adjusted_p_value, errors="coerce")
    frame = tested.loc[q.le(qmax)]
    if ligand != "All": frame = frame.loc[frame.ligand.eq(ligand)]
    if receptor != "All": frame = frame.loc[frame.receptor.eq(receptor)]
    if frame.empty:
        st.info("No tested interaction rows pass the selected edge filters.")
        return

    autocrine = frame.loc[frame["sender_cell_type"].astype(str) == frame["receiver_cell_type"].astype(str)]
    paracrine = frame.loc[frame["sender_cell_type"].astype(str) != frame["receiver_cell_type"].astype(str)]
    m1, m2, m3 = st.columns(3)
    with m1: _metric_card("Filtered directed rows", f"{len(frame):,}")
    with m2: _metric_card("Intercellular rows", f"{len(paracrine):,}")
    with m3: _metric_card("Autocrine (self-loop) rows", f"{len(autocrine):,}", "Displayed separately below")

    fig = build_network_figure(frame, top_n_edges=top_n_edges, mappings=mappings,
                               cell_type_compartments=run["cell_type_compartments"])
    if fig is not None:
        st.plotly_chart(fig, use_container_width=True)
        st.download_button("Export network (HTML)", fig.to_html(full_html=True, include_plotlyjs="cdn"),
                           file_name="full_analysis_candidate_network.html", mime="text/html")

    if not autocrine.empty:
        with st.expander(f"Autocrine / self-loop interactions ({len(autocrine):,} rows across {autocrine.sender_cell_type.nunique()} cell types)"):
            auto_summary = (autocrine.groupby("sender_cell_type", observed=True, as_index=False)
                            .agg(autocrine_pairs=("database_interaction_id", "nunique"),
                                 mean_score=("interaction_expression_score", "mean"),
                                 min_q=("adjusted_p_value", "min"))
                            .sort_values(["autocrine_pairs", "mean_score"], ascending=[False, False]))
            st.dataframe(auto_summary, use_container_width=True, hide_index=True)

    st.subheader("Sender versus receiver heatmap")
    heat_metric = st.selectbox("Heatmap metric", [
        "Significant interaction count", "Mean expression score", "-log10(min q)",
    ], key="net_heat_metric")
    if heat_metric == "-log10(min q)":
        st.caption("Caution: 26,732 of 28,143 significant rows tie at the 1,000-permutation floor (empirical p = 1/1001; q = 0.001632), so -log10(min q) saturates around 2.79.")
    heat = build_sender_receiver_heatmap(frame, metric=heat_metric)
    if heat is not None:
        st.plotly_chart(heat, use_container_width=True)

    st.subheader("Compartment-level crosstalk (Decidua, Placenta, Blood)")
    comp_fig = build_compartment_matrix(frame, run["cell_type_compartments"])
    if comp_fig is not None:
        st.plotly_chart(comp_fig, use_container_width=True)
        st.caption("Note: statistical scoring was performed per annotation cell type (not regrouped by location); each annotation is mapped here to its modal tissue compartment from Data/meta_10x.txt.")

    st.subheader("CellPhoneDB-style ligand-receptor dot plot")
    d1, d2 = st.columns(2)
    with d1: n_lr = st.slider("Top ligand-receptor pairs", 5, 30, 15, 1, key="dot_lr")
    with d2: n_cp = st.slider("Top sender-receiver pairs", 5, 30, 20, 1, key="dot_cp")
    dot_fig = build_lr_dotplot(frame, mappings, max_lr_pairs=n_lr, max_cell_pairs=n_cp)
    if dot_fig is not None:
        st.plotly_chart(dot_fig, use_container_width=True)
        st.caption("Permutation floor caveat: with 1,000 permutations, minimum empirical p = 1/1001 (0.000999); tied minimum q-values (0.001632) do not differentiate evidence strength among floor-tied pairs.")

    st.subheader("Interaction rows behind the view")
    ranked = _attach_readable_pairs(frame.sort_values(["adjusted_p_value", "interaction_expression_score"],
                                                      ascending=[True, False]).head(500), mappings)
    detail_cols = ["sender_cell_type", "receiver_cell_type", "ligand_label", "receptor_label",
                   "interaction_expression_score", "empirical_p_value", "adjusted_p_value",
                   "database_interaction_id"]
    st.caption(f"Showing the 500 top-ranked of {len(frame):,} rows matching the current filters.")
    st.dataframe(ranked[detail_cols], use_container_width=True, hide_index=True)


def render_model_comparison(run: dict[str, Any]) -> None:
    st.title("Historical ANN/CNN Comparison")
    st.info("Scope separation: these six historical experiments trained on same-Fetus vs. different-Fetus proxy labels. They do not predict ligand-receptor cell communication.")
    st.error("VGGNet-CNN collapse alert: VGGNet-CNN achieved Accuracy = 0.4991 and Recall = 1.0000 because it predicted every test example as positive (confusion matrix TN=0, FP=280, FN=0, TP=279). Its F1 score (0.6659) does not reflect useful discrimination.")
    models = run["models"]
    if models.empty:
        st.warning("Historical ANN/CNN result JSONs were not found.")
        return
    st.caption(f"Architectures represented: {models.architecture.nunique()} (historical results, kept separate from the biological pipeline).")
    st.dataframe(models, use_container_width=True, hide_index=True)
    metric = st.selectbox("Metric", ["accuracy", "precision", "recall", "f1"], key="model_metric")
    fig = px.bar(models, x="architecture", y=metric, color="model", barmode="group",
                 color_discrete_sequence=[PALETTE["teal"], PALETTE["coral"]],
                 title=f"Original proxy classification - {metric.title()} (non-comparable data subsets)")
    fig.update_yaxes(range=[0, 1.05])
    st.plotly_chart(fig, use_container_width=True)

    st.subheader("Per-notebook configuration differences (why cross-architecture scores are not a controlled benchmark)")
    st.caption("Each notebook used a different cell subsample, gene count, and random seed, and applied StandardScaler/pair splitting with cell reuse across splits (docs/PROJECT_AUDIT.md).")
    st.dataframe(HISTORICAL_NOTEBOOK_CONFIGS, use_container_width=True, hide_index=True)


def render_explainability(run: dict[str, Any]) -> None:
    st.title("Expression Contributions")
    st.info("No validated ANN/CNN-to-interaction explainability connection exists. This page inspects only the transcript-expression components used by the biological score.")
    scores, expr, mappings = run["scores"], run["expression"], run["gene_mappings"]
    evaluable = scores.loc[scores.empirical_p_value.notna()]
    if evaluable.empty or expr.empty:
        st.info("No evaluable expression detail is available.")
        return

    ids = _observed_text_options(evaluable.database_interaction_id)
    chosen_id = st.selectbox("Evaluated interaction", ids, key="explain_interaction")
    rows = _attach_readable_pairs(evaluable.loc[evaluable.database_interaction_id.eq(chosen_id)], mappings)
    labels = rows.apply(lambda r: f"{r.sender_cell_type} -> {r.receiver_cell_type} (score={r.interaction_expression_score:.3f}, q={r.adjusted_p_value:.4g})", axis=1).tolist()
    selected_label = st.selectbox("Sender -> receiver", labels, key="explain_pair")
    row = rows.iloc[labels.index(selected_label)]

    st.markdown(f"**{row.ligand_label}** (Sender: `{row.sender_cell_type}`) -> **{row.receptor_label}** (Receiver: `{row.receiver_cell_type}`)")
    st.write("Ligand subunits:", data.format_subunit_symbols(row.ligand_subunits, row.ligand_genes, mappings))
    st.write("Receptor subunits:", data.format_subunit_symbols(row.receptor_subunits, row.receptor_genes, mappings))
    st.write(f"Observed arithmetic-mean score = ({row.ligand_expression:.4g} + {row.receptor_expression:.4g}) / 2 = **{row.interaction_expression_score:.4g}** (q = {row.adjusted_p_value:.4g})")

    contributions = []
    for side, cell, field in (("Ligand", row.sender_cell_type, "ligand_genes"),
                              ("Receptor", row.receiver_cell_type, "receptor_genes")):
        genes = [x for x in str(getattr(row, field)).split(";") if x and x != "nan"]
        if genes:
            subset = expr.loc[expr.ensembl_id.isin(genes) & expr.cell_type.eq(str(cell)),
                              ["cell_type", "gene_id", "ensembl_id", "mean_expression", "percent_expressing"]].copy()
            subset.insert(0, "side", side)
            contributions.append(subset)
    if contributions:
        contrib_df = pd.concat(contributions, ignore_index=True)
        contrib_df["mean_expression"] = pd.to_numeric(contrib_df["mean_expression"], errors="coerce")
        contrib_df["percent_expressing"] = pd.to_numeric(contrib_df["percent_expressing"], errors="coerce")
        fig = build_subunit_chart(contrib_df, threshold_percent=10.0)
        if fig is not None:
            st.plotly_chart(fig, use_container_width=True)
        st.dataframe(contrib_df, use_container_width=True, hide_index=True)
    else:
        st.info("No gene-level contribution rows are available for this record.")
    st.caption("Minimum-subunit rule: a multi-subunit complex takes the minimum mean expression and minimum percent expressing among all required subunits. Observed expression values feed a descriptive score, not a binding probability.")


def render_reports(run: dict[str, Any]) -> None:
    st.title("Reports & Provenance")
    st.caption(f"Full analysis: `{data.analysis_dir().relative_to(PROJECT_ROOT).as_posix()}`")
    artifacts = run["paths"]
    for label, key in (("Significant interactions", "significant_interactions"),
                       ("Interaction coverage", "interaction_coverage")):
        path = artifacts[key]
        if path.is_file():
            st.download_button(f"Download {label} CSV", path.read_bytes(), file_name=path.name,
                               mime="text/csv", key=f"report_{key}")
    config = run.get("analysis_config", {})
    st.download_button("Download analysis configuration", json.dumps(config, indent=2),
                       file_name="full_analysis_v2_config.json", mime="application/json")

    bio_figs = data.biological_figure_paths()
    if bio_figs:
        st.subheader("Static biological figures (docs/figures/)")
        for fig_path in bio_figs:
            with st.expander(fig_path.name):
                st.image(str(fig_path), caption=fig_path.name)
                st.download_button(f"Download {fig_path.name}", fig_path.read_bytes(), file_name=fig_path.name,
                                   mime="image/png", key=f"bio_fig_{fig_path.name}")

    st.subheader("Run summary & provenance")
    st.json(run["summary"] or {"status": "Analysis summary unavailable"})
    st.json(run["expression_coverage"] or {"status": "Expression coverage manifest unavailable"})
    provenance = data.read_json(PROJECT_ROOT / "Data" / "database" / "cellphonedb_v2" / "provenance.json")
    st.json(provenance or {"status": "CellPhoneDB provenance manifest unavailable"})

    st.subheader("Interactive HTML exports")
    heatmap = build_heatmap(run["expression"], mapped_only=True)
    if heatmap is not None:
        st.download_button("Download top-mapped expression heatmap (HTML)",
                           heatmap.to_html(full_html=True, include_plotlyjs="cdn"),
                           file_name="expression_heatmap.html", mime="text/html", key="report_heatmap")
    tested = run["scores"].loc[run["scores"].empirical_p_value.notna()]
    network = build_network_figure(tested, top_n_edges=40, mappings=run["gene_mappings"],
                                   cell_type_compartments=run["cell_type_compartments"])
    if network is not None:
        st.download_button("Download top-40 candidate network (HTML)",
                           network.to_html(full_html=True, include_plotlyjs="cdn"),
                           file_name="candidate_network.html", mime="text/html", key="report_network")

    st.subheader("Historical ANN/CNN experiment figures")
    for path in data.original_plot_paths():
        with st.expander(path.name):
            st.image(str(path), caption=f"Historical proxy experiment plot - {path.name}")
            st.download_button(f"Download {path.name}", path.read_bytes(), file_name=path.name,
                               mime="image/png", key=f"original_plot_{path.name}")


PAGE_RENDERERS = {"Overview": render_overview, "Cell Explorer": render_cell_explorer,
                  "Ligand-Receptor Explorer": render_ligand_receptor,
                  "Communication Network": render_network, "Model Comparison": render_model_comparison,
                  "Explainability": render_explainability, "Reports": render_reports}


def main() -> None:
    st.set_page_config(page_title="MFI CellComm-AI Dashboard", page_icon="-", layout="wide",
                       initial_sidebar_state="expanded")
    with st.sidebar: dark = st.toggle("Dark appearance", value=False, key="dark_appearance")
    pio.templates.default = "plotly_dark" if dark else "plotly_white"
    bg, surface, fg = ("#0c1722", "#172839", "#e8f0f4") if dark else ("#f5f8fa", "white", "#18324B")
    border = "#2d455a" if dark else "#d9e4e9"
    st.markdown(f"""<style>.stApp {{background:linear-gradient(135deg,{bg} 0%,{surface} 100%);color:{fg}}}
    [data-testid="stSidebar"] {{background:#18324B}} [data-testid="stSidebar"] * {{color:#f2f7fa!important}}
    h1,h2,h3 {{color:{fg};letter-spacing:-.02em}} div[data-testid="stMetric"] {{background:{surface};
    border:1px solid {border};padding:16px 18px;border-radius:14px}}</style>""", unsafe_allow_html=True)
    with st.sidebar:
        st.markdown("## - CellComm-AI")
        st.caption("Maternal-fetal interface research")
        page = st.selectbox("Navigate", PAGES, key="page_navigation")
        st.caption("Read-only saved outputs")
    try:
        run = cached_run_data()
    except Exception as exc:
        st.error(f"Could not load saved project outputs: {exc}")
        run = {"paths": {}, "summary": {}, "expression_coverage": {}, "scores": pd.DataFrame(),
               "coverage": pd.DataFrame(), "expression": pd.DataFrame(), "cell_counts": pd.DataFrame(),
               "compartment_counts": pd.DataFrame(), "cell_type_compartments": pd.DataFrame(),
               "gene_mappings": {}, "models": pd.DataFrame(), "inventory": {}, "analysis_config": {}}
    PAGE_RENDERERS[page](run)


if __name__ == "__main__":
    main()
