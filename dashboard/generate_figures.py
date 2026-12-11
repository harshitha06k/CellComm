"""Generate static biological summary figures in docs/figures/ from saved Stage 7 outputs."""
from __future__ import annotations

import sys
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dashboard import data_access as data  # noqa: E402

FIG_DIR = PROJECT_ROOT / "docs" / "figures"
PALETTE = {
    "ink": "#18324B",
    "teal": "#167D83",
    "blue": "#4D78A8",
    "coral": "#D47764",
    "gold": "#D4A64A",
    "muted": "#5E7183",
}
COMPARTMENT_COLORS = {
    "Decidua": "#167D83",
    "Placenta": "#4D78A8",
    "Blood": "#D47764",
}


def _configure_style() -> None:
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": "#C7D3DD",
        "axes.labelcolor": PALETTE["ink"],
        "xtick.color": PALETTE["ink"],
        "ytick.color": PALETTE["ink"],
        "text.color": PALETTE["ink"],
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.titleweight": "bold",
    })


def _attach_pair_labels(df: pd.DataFrame, mappings: dict) -> pd.DataFrame:
    out = df.copy()
    keys = out[["ligand", "receptor", "ligand_genes", "receptor_genes"]].drop_duplicates()
    l_map = {
        (str(r.ligand), str(r.ligand_genes)): data.resolve_partner_symbol(r.ligand, r.ligand_genes, mappings)["label"]
        for r in keys.itertuples(index=False)
    }
    r_map = {
        (str(r.receptor), str(r.receptor_genes)): data.resolve_partner_symbol(r.receptor, r.receptor_genes, mappings)["label"]
        for r in keys.itertuples(index=False)
    }
    out["ligand_label"] = [l_map[(str(l), str(lg))] for l, lg in zip(out["ligand"], out["ligand_genes"])]
    out["receptor_label"] = [r_map[(str(r), str(rg))] for r, rg in zip(out["receptor"], out["receptor_genes"])]
    out["pair_label"] = out["ligand_label"] + " -> " + out["receptor_label"]
    return out


def make_pipeline_coverage(summary: dict, coverage: pd.DataFrame, tested_rows: int, sig_01: int, out_dir: Path) -> Path:
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 5.2))
    fig.suptitle("CellPhoneDB v2.0.0 Analysis Coverage by Measurement Unit (Full Run: 64,734 Cells, 1,000 Permutations)",
                 fontsize=13, fontweight="bold", y=0.98)

    total_db = int(summary["interactions"])
    both_mapped = int(summary["both_partners_mapped"])
    eligible = int((coverage["both_partners_mapped"].astype(bool) & coverage["direction_resolvable"].astype(bool)).sum())
    active_lr = int(summary["interactions_passing_expression_threshold"])

    labels_1 = [
        "Curated v2.0.0\ninteractions",
        "Both partners mapped &\nsubunits available",
        "Mapped & direction-\nresolvable (eligible)",
        "Passing >=10% gate in\n>=1 cell-type pair",
    ]
    vals_1 = [total_db, both_mapped, eligible, active_lr]
    colors_1 = [PALETTE["ink"], PALETTE["blue"], PALETTE["teal"], PALETTE["coral"]]
    y1 = np.arange(len(labels_1))[::-1]
    bars1 = ax1.barh(y1, vals_1, color=colors_1, height=0.58)
    ax1.set_yticks(y1, labels_1)
    ax1.set_xlabel("Unique database interaction IDs (count)")
    ax1.set_title("A. Interaction-Level Coverage (Unit: Curated IDs)")
    ax1.set_xlim(0, max(vals_1) * 1.24)
    ax1.grid(axis="x", alpha=0.25)
    for bar, v in zip(bars1, vals_1):
        ax1.text(v + 20, bar.get_y() + bar.get_height() / 2, f"{v:,} ({v / total_db * 100:.1f}%)",
                 va="center", fontweight="bold", fontsize=9.5)

    sig_05 = int(summary["statistically_significant_interaction_cell_type_pairs"])
    total_grid = int(summary["result_rows"])
    labels_2 = [
        "Full directed grid\n(1,396 x 32 x 32)",
        "Tested directed rows\n(passing >=10% gate)",
        "Significant rows\n(BH-FDR q < 0.05)",
        "At 1,000-perm floor\n(BH-FDR q < 0.01)",
    ]
    vals_2 = [total_grid, tested_rows, sig_05, sig_01]
    colors_2 = ["#94A5B5", PALETTE["teal"], PALETTE["coral"], PALETTE["gold"]]
    y2 = np.arange(len(labels_2))[::-1]
    bars2 = ax2.barh(y2, vals_2, color=colors_2, height=0.58)
    ax2.set_yticks(y2, labels_2)
    ax2.set_xscale("log")
    ax2.set_xlabel("Directed interaction x sender x receiver rows (log scale)")
    ax2.set_title("B. Directed Pair-Row Coverage (Unit: Directed Rows)")
    ax2.set_xlim(10_000, total_grid * 6.5)
    ax2.grid(axis="x", alpha=0.25)
    for bar, v in zip(bars2, vals_2):
        ax2.text(v * 1.12, bar.get_y() + bar.get_height() / 2, f"{v:,}",
                 va="center", fontweight="bold", fontsize=9.5)

    caption = textwrap.fill(
        "Caption: Left panel reports unique CellPhoneDB v2.0.0 interaction records (38 unmapped/incomplete, "
        "358 mapped but direction-ambiguous). Right panel reports directed sender-receiver x interaction rows (different unit; log scale).",
        width=118,
    )
    fig.text(0.5, 0.015, caption, ha="center", va="bottom", fontsize=8.8, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.07, 1, 0.93])
    out = out_dir / "pipeline_coverage.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    return out


def make_sender_receiver_heatmap(sig: pd.DataFrame, out_dir: Path) -> Path:
    matrix = sig.pivot_table(
        index="sender_cell_type", columns="receiver_cell_type",
        values="database_interaction_id", aggfunc="count", fill_value=0,
    )
    order = matrix.sum(axis=1).sort_values(ascending=False).index.tolist()
    matrix = matrix.loc[order, order]

    fig, ax = plt.subplots(figsize=(12.2, 10.2))
    im = ax.imshow(matrix.values, cmap="YlGnBu", aspect="auto")
    cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
    cbar.set_label("Significant directed interactions (BH-FDR q < 0.05)", fontsize=10)

    ax.set_xticks(np.arange(len(order)), order, rotation=55, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(order)), order, fontsize=8.5)
    ax.set_xlabel("Receiver cell type (annotation)")
    ax.set_ylabel("Sender cell type (annotation)")
    ax.set_title("Directed Significant Interaction Counts Across 32 x 32 Cell-Type Pairs (Seed 42, 1,000 Permutations)",
                 pad=14)

    caption = textwrap.fill(
        "Caption: Count of CellPhoneDB v2.0.0 interactions with BH-FDR q < 0.05 per ordered sender -> receiver cell-type pair "
        "(total = 28,143 rows; expression-based hypothesis-generating counts, not proof of physical binding).",
        width=110,
    )
    fig.text(0.5, 0.01, caption, ha="center", va="bottom", fontsize=8.6, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.05, 1, 0.98])
    out = out_dir / "sender_receiver_heatmap.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    return out


def make_cell_type_hubs(sig: pd.DataFrame, cell_compartments: pd.DataFrame, out_dir: Path) -> Path:
    loc_map = dict(zip(cell_compartments["cell_type"], cell_compartments["primary_compartment"]))
    senders = sig.groupby("sender_cell_type", as_index=False)["database_interaction_id"].count().rename(
        columns={"sender_cell_type": "cell_type", "database_interaction_id": "count"})
    receivers = sig.groupby("receiver_cell_type", as_index=False)["database_interaction_id"].count().rename(
        columns={"receiver_cell_type": "cell_type", "database_interaction_id": "count"})
    top_s = senders.sort_values("count", ascending=False).head(15).iloc[::-1]
    top_r = receivers.sort_values("count", ascending=False).head(15).iloc[::-1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.5, 6.2))
    fig.suptitle("Top 15 Sender and Receiver Cell-Type Hubs (Count of Significant Directed Rows, q < 0.05)",
                 fontsize=13, fontweight="bold", y=0.98)

    for ax, df, title in ((ax1, top_s, "Top Sender Cell Types (Outgoing Ligand)"),
                          (ax2, top_r, "Top Receiver Cell Types (Incoming Receptor)")):
        colors = [COMPARTMENT_COLORS.get(loc_map.get(ct, ""), PALETTE["blue"]) for ct in df["cell_type"]]
        bars = ax.barh(df["cell_type"], df["count"], color=colors, height=0.65)
        ax.set_xlabel("Significant directed interaction rows (q < 0.05)")
        ax.set_title(title)
        ax.set_xlim(0, max(df["count"]) * 1.16)
        ax.grid(axis="x", alpha=0.25)
        for bar, val in zip(bars, df["count"]):
            ax.text(val + 18, bar.get_y() + bar.get_height() / 2, f"{val:,}", va="center", fontsize=8.8, fontweight="bold")

    handles = [plt.Rectangle((0, 0), 1, 1, color=col, label=f"Primary compartment: {loc}")
               for loc, col in COMPARTMENT_COLORS.items()]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.92), ncol=3, frameon=False, fontsize=9.5)
    fig.text(0.5, 0.012,
             "Caption: Total significant directed rows (BH-FDR < 0.05) sent or received across all 32 partner cell types. "
             "Bars are colored by each cell type's modal location in aligned metadata.",
             ha="center", fontsize=8.6, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.04, 1, 0.87])
    out = out_dir / "cell_type_hubs.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def make_compartment_crosstalk(sig: pd.DataFrame, comp_counts: pd.DataFrame,
                               cell_compartments: pd.DataFrame, out_dir: Path) -> Path:
    loc_map = dict(zip(cell_compartments["cell_type"], cell_compartments["primary_compartment"]))
    work = sig.loc[:, ["sender_cell_type", "receiver_cell_type", "interaction_expression_score"]].copy()
    work["sender_loc"] = work["sender_cell_type"].map(loc_map)
    work["receiver_loc"] = work["receiver_cell_type"].map(loc_map)
    order = ["Decidua", "Placenta", "Blood"]
    agg = (work.groupby(["sender_loc", "receiver_loc"], as_index=False)
           .agg(pairs=("interaction_expression_score", "count"),
                mean_score=("interaction_expression_score", "mean")))
    mat_cnt = agg.pivot(index="sender_loc", columns="receiver_loc", values="pairs").reindex(index=order, columns=order).fillna(0)
    mat_score = agg.pivot(index="sender_loc", columns="receiver_loc", values="mean_score").reindex(index=order, columns=order)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.0, 5.2))
    fig.suptitle("Maternal-Fetal Tissue Compartments: Cell Representation and Crosstalk Summary (64,734 Cells)",
                 fontsize=13, fontweight="bold", y=0.98)

    comp_ordered = comp_counts.set_index("location").reindex(order).reset_index()
    bars = ax1.bar(comp_ordered["location"], comp_ordered["cells"],
                   color=[COMPARTMENT_COLORS[l] for l in comp_ordered["location"]], width=0.55)
    ax1.set_title("A. Aligned Cell Counts by Location (Meta_10x)")
    ax1.set_ylabel("Cells (count)")
    ax1.set_xlabel("Metadata tissue compartment (location)")
    ax1.set_ylim(0, max(comp_ordered["cells"]) * 1.18)
    ax1.grid(axis="y", alpha=0.25)
    total_cells = int(comp_ordered["cells"].sum())
    for bar, v in zip(bars, comp_ordered["cells"]):
        ax1.text(bar.get_x() + bar.get_width() / 2, v + 600, f"{v:,}\n({v / total_cells * 100:.1f}%)",
                 ha="center", va="bottom", fontsize=9.2, fontweight="bold")

    im = ax2.imshow(mat_cnt.values, cmap="YlGnBu", aspect="auto")
    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.04)
    cbar.set_label("Significant directed rows (q < 0.05)")
    ax2.set_xticks(np.arange(len(order)), order)
    ax2.set_yticks(np.arange(len(order)), order)
    ax2.set_xlabel("Receiver primary compartment")
    ax2.set_ylabel("Sender primary compartment")
    ax2.set_title("B. Significant Interactions by Primary Compartment")
    vmax = mat_cnt.values.max()
    for i, r in enumerate(order):
        for j, c in enumerate(order):
            val = int(mat_cnt.loc[r, c])
            sc = float(mat_score.loc[r, c])
            txt_color = "white" if val > vmax * 0.58 else PALETTE["ink"]
            ax2.text(j, i, f"{val:,}\n(mean {sc:.2f})", ha="center", va="center",
                     color=txt_color, fontsize=9.2, fontweight="bold")

    caption = textwrap.fill(
        "Caption: Left: verified cell counts per location from aligned cell_ids.json. Right: significant directed rows aggregated by each "
        "annotation's modal location (28/32 annotations also contain minor cells in secondary compartments; scoring ran per annotation).",
        width=115,
    )
    fig.text(0.5, 0.012, caption, ha="center", va="bottom", fontsize=8.5, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.075, 1, 0.92])
    out = out_dir / "compartment_crosstalk.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    return out


def make_lr_dotplot(sig: pd.DataFrame, mappings: dict, out_dir: Path) -> Path:
    df = _attach_pair_labels(sig, mappings)
    df["cell_pair"] = df["sender_cell_type"].astype(str) + " -> " + df["receiver_cell_type"].astype(str)

    top_lrs = (df.groupby("pair_label", as_index=False)
               .agg(n=("sender_cell_type", "count"), peak=("interaction_expression_score", "max"))
               .sort_values(["n", "peak"], ascending=[False, False])
               .head(20)["pair_label"].tolist())
    sub = df.loc[df["pair_label"].isin(top_lrs)].copy()
    top_cps = (sub.groupby("cell_pair", as_index=False)
               .agg(n=("pair_label", "count"), mean_score=("interaction_expression_score", "mean"))
               .sort_values(["n", "mean_score"], ascending=[False, False])
               .head(20)["cell_pair"].tolist())
    sub = sub.loc[sub["cell_pair"].isin(top_cps)].copy()
    sub["neg_log10_q"] = -np.log10(sub["adjusted_p_value"].clip(lower=1e-300))

    agg = (sub.groupby(["pair_label", "cell_pair"], as_index=False)
           .agg(score=("interaction_expression_score", "mean"),
                neg_log10_q=("neg_log10_q", "max")))
    x_idx = {lbl: i for i, lbl in enumerate(top_lrs)}
    y_order = list(reversed(top_cps))
    y_idx = {lbl: i for i, lbl in enumerate(y_order)}
    agg["x"] = agg["pair_label"].map(x_idx)
    agg["y"] = agg["cell_pair"].map(y_idx)

    fig, ax = plt.subplots(figsize=(15.2, 9.8))
    sizes = 35.0 + 38.0 * agg["neg_log10_q"].clip(upper=3.5)
    sc = ax.scatter(agg["x"], agg["y"], s=sizes, c=agg["score"], cmap="YlOrRd",
                    edgecolors=PALETTE["ink"], linewidths=0.55, alpha=0.92)
    cbar = fig.colorbar(sc, ax=ax, fraction=0.025, pad=0.02)
    cbar.set_label("Interaction expression score (mean of ligand & receptor)", fontsize=9.5)

    for q_val, label in ((0.05, "q = 0.05 (-log10 = 1.3)"), (0.01, "q = 0.01 (-log10 = 2.0)"), (0.001632, "Floor q = 0.0016 (-log10 = 2.79)")):
        nlq = min(-np.log10(q_val), 3.5)
        ax.scatter([], [], s=35.0 + 38.0 * nlq, c="#D9D9D9", edgecolors=PALETTE["ink"], linewidths=0.6, label=label)
    ax.legend(title="Dot size: -log10(BH-FDR q)", loc="lower center", bbox_to_anchor=(0.5, 1.01),
              ncol=3, frameon=True, fontsize=8.8, title_fontsize=9.0)

    ax.set_xticks(np.arange(len(top_lrs)), top_lrs, rotation=42, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(y_order)), y_order, fontsize=8.8)
    ax.set_xlabel("Top 20 active ligand -> receptor pairs (verified gene symbols)")
    ax.set_ylabel("Top 20 directed sender -> receiver cell-type pairs")
    fig.suptitle("CellPhoneDB-Style Dot Plot: Top 20 Ligand-Receptor Pairs Across Leading Cell-Type Pairs",
                 fontsize=13, fontweight="bold", y=0.985)
    ax.grid(alpha=0.22, linestyle="--")

    caption = textwrap.fill(
        "Caption: Color encodes arithmetic-mean expression score; dot size encodes -log10(BH-FDR q). Note: with 1,000 permutations, "
        "26,732 of 28,143 significant rows tie at the empirical floor (p = 1/1001, q = 0.001632); tied dot sizes do not differentiate evidence strength.",
        width=125,
    )
    fig.text(0.5, 0.01, caption, ha="center", va="bottom", fontsize=8.5, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.055, 1, 0.90])
    out = out_dir / "ligand_receptor_dotplot.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.2)
    plt.close(fig)
    return out


def make_top_lr_pairs(sig: pd.DataFrame, mappings: dict, out_dir: Path) -> Path:
    df = _attach_pair_labels(sig, mappings)
    grp = (df.groupby(["database_interaction_id", "pair_label"], as_index=False)
           .agg(sig_pairs=("sender_cell_type", "count"),
                mean_score=("interaction_expression_score", "mean"),
                max_score=("interaction_expression_score", "max")))
    top_prev = grp.sort_values(["sig_pairs", "mean_score"], ascending=[False, False]).head(15).iloc[::-1]
    top_peak = grp.sort_values(["max_score", "sig_pairs"], ascending=[False, False]).head(15).iloc[::-1]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15.5, 6.8))
    fig.suptitle("Leading Significant Ligand-Receptor Axes by Prevalence and Peak Expression Score",
                 fontsize=13, fontweight="bold", y=0.98)

    b1 = ax1.barh(top_prev["pair_label"], top_prev["sig_pairs"], color=PALETTE["teal"], height=0.65)
    ax1.set_title("A. Top 15 by Number of Significant Directed Cell Pairs")
    ax1.set_xlabel("Significant directed cell-type pairs (q < 0.05; max 1,024)")
    ax1.set_xlim(0, max(top_prev["sig_pairs"]) * 1.18)
    ax1.tick_params(axis="y", labelsize=8.5)
    ax1.grid(axis="x", alpha=0.25)
    for bar, v in zip(b1, top_prev["sig_pairs"]):
        ax1.text(v + 8, bar.get_y() + bar.get_height() / 2, f"{v:,}", va="center", fontsize=8.5, fontweight="bold")

    b2 = ax2.barh(top_peak["pair_label"], top_peak["max_score"], color=PALETTE["coral"], height=0.65)
    ax2.set_title("B. Top 15 by Peak Interaction Expression Score")
    ax2.set_xlabel("Peak interaction expression score (log1p CPM mean)")
    ax2.set_xlim(0, max(top_peak["max_score"]) * 1.18)
    ax2.tick_params(axis="y", labelsize=8.5)
    ax2.grid(axis="x", alpha=0.25)
    for bar, v in zip(b2, top_peak["max_score"]):
        ax2.text(v + 0.06, bar.get_y() + bar.get_height() / 2, f"{v:.2f}", va="center", fontsize=8.5, fontweight="bold")

    fig.text(0.5, 0.012,
             "Caption: Left ranks interactions by breadth across the 1,024 directed cell-type combinations; right ranks by maximum observed "
             "expression-based interaction score. Gene symbols are joined from CellPhoneDB v2.0.0 gene_input.csv.",
             ha="center", fontsize=8.5, color=PALETTE["muted"])
    plt.tight_layout(rect=[0, 0.04, 1, 0.93])
    out = out_dir / "top_ligand_receptor_pairs.png"
    fig.savefig(out, dpi=300)
    plt.close(fig)
    return out


def generate_all_figures() -> list[Path]:
    """Generate all six static biological figures from saved Stage 7 artifacts."""
    _configure_style()
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    paths = data.analysis_artifacts()
    summary = data.read_json(paths["analysis_summary"])
    coverage = pd.read_csv(paths["interaction_coverage"])
    sig = pd.read_csv(paths["significant_interactions"])
    # Stream only p-value columns from the 272 MB score CSV to get exact tested/q<0.01 counts.
    p_cols = pd.read_csv(paths["interaction_scores"], usecols=["empirical_p_value", "adjusted_p_value"])
    tested_rows = int(p_cols["empirical_p_value"].notna().sum())
    sig_01 = int(pd.to_numeric(p_cols["adjusted_p_value"], errors="coerce").lt(0.01).sum())

    mappings = data.load_gene_symbol_mappings()
    comp_counts = data.load_compartment_counts()
    cell_compartments = data.load_cell_type_compartments()

    return [
        make_pipeline_coverage(summary, coverage, tested_rows, sig_01, FIG_DIR),
        make_sender_receiver_heatmap(sig, FIG_DIR),
        make_cell_type_hubs(sig, cell_compartments, FIG_DIR),
        make_compartment_crosstalk(sig, comp_counts, cell_compartments, FIG_DIR),
        make_lr_dotplot(sig, mappings, FIG_DIR),
        make_top_lr_pairs(sig, mappings, FIG_DIR),
    ]


if __name__ == "__main__":
    created = generate_all_figures()
    for p in created:
        print(f"Generated: {p.relative_to(PROJECT_ROOT).as_posix()} ({p.stat().st_size:,} bytes)")
