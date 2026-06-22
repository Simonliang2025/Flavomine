"""Publication-oriented matplotlib rendering for FlavoMine pathway diagrams."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

from flavomine.pathway_templates import PATHWAY_NAMES, get_pathway_templates
from flavomine.utils_ids import shorten_label


CONF_BORDER = {"High": "#111111", "Medium": "#666666", "Low": "#B8B8B8"}
NO_EXPR_FILL = "#F2F4F7"
EMPTY_FILL = "#FAFAFA"
METABOLITE_FILL = "#F6F7F9"
REACTION_FILL = "#E8F1FA"
ARROW_COLOR = "#4B5563"
HIGHLIGHT = "#FFD166"


def make_cmap(palette: str | None) -> LinearSegmentedColormap:
    """Create a continuous expression palette from low,mid,high hex colors."""
    if palette:
        colors = [part.strip() for part in palette.split(",") if part.strip()]
        if len(colors) >= 2:
            return LinearSegmentedColormap.from_list("flavomine_custom_expr", colors)
    return LinearSegmentedColormap.from_list("flavomine_expr", ["#F7F7F7", "#FDBE85", "#B2182B"])


def _setup_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.linewidth": 1.2,
        }
    )


def _expr_label(transform: str, summary_method: str, has_counts: bool) -> str:
    if not has_counts:
        return ""
    if transform == "log2":
        return f"log2({summary_method} expression + 1)"
    if transform == "raw":
        return f"{summary_method} expression"
    return f"log10({summary_method} expression + 1)"


def _draw_round_box(
    ax,
    x: float,
    y: float,
    text: str,
    facecolor,
    width: float,
    height: float,
    edgecolor: str = "#777777",
    lw: float = 1.0,
    fontsize: float = 8,
    text_color: str = "#111111",
    radius: float = 0.06,
) -> None:
    patch = FancyBboxPatch(
        (x - width / 2, y - height / 2),
        width,
        height,
        boxstyle=f"round,pad=0.035,rounding_size={radius}",
        linewidth=lw,
        edgecolor=edgecolor,
        facecolor=facecolor,
        zorder=2,
    )
    ax.add_patch(patch)
    ax.text(
        x,
        y,
        text,
        ha="center",
        va="center",
        fontsize=fontsize,
        linespacing=1.15,
        color=text_color,
        zorder=3,
    )


def _candidate_label(rows: pd.DataFrame, show_topn: int, has_counts: bool) -> str:
    if rows.empty:
        return "no candidate"
    labels = []
    for _, row in rows.head(show_topn).iterrows():
        gene = shorten_label(row.get("gene_id_for_expression") or row.get("query_id"), 18)
        if has_counts and pd.notna(row.get("expr_value")):
            labels.append(f"{gene}")
        else:
            labels.append(gene)
    return "\n".join(labels)


def _candidate_node_style(rows: pd.DataFrame, has_counts: bool, cmap, norm, highlight_genes: set[str]):
    if rows.empty:
        return EMPTY_FILL, "#D1D5DB", 0.9
    top = rows.iloc[0]
    face = NO_EXPR_FILL
    if has_counts and norm is not None and pd.notna(top.get("expr_value")):
        face = cmap(norm(float(top["expr_value"])))
    edge = CONF_BORDER.get(str(top.get("family_assignment_confidence")), "#B8B8B8")
    lw = 1.5 if str(top.get("family_assignment_confidence")) == "High" else 1.0
    genes = {str(v) for v in rows["gene_id_for_expression"].dropna()} | {str(v) for v in rows["query_id"].dropna()}
    if genes & highlight_genes:
        edge = HIGHLIGHT
        lw = 3.0
    return face, edge, lw


def _pathway_norm(step_candidates: pd.DataFrame, has_counts: bool):
    if not has_counts or step_candidates.empty or "expr_value" not in step_candidates.columns:
        return None
    values = pd.to_numeric(step_candidates["expr_value"], errors="coerce").dropna()
    if values.empty:
        return None
    vmin = float(values.quantile(0.05))
    vmax = float(values.quantile(0.95))
    if vmax <= vmin:
        vmax = vmin + 1.0
    return Normalize(vmin=vmin, vmax=vmax)


def _step_rows(step_candidates: pd.DataFrame, pathway_id: str, step_id: str, show_topn: int) -> pd.DataFrame:
    if step_candidates.empty:
        return step_candidates
    rows = step_candidates[
        (step_candidates["pathway_id"] == pathway_id)
        & (step_candidates["step_id"] == step_id)
        & (step_candidates["rank_in_step"].notna())
    ].copy()
    if rows.empty:
        return rows
    rows["expr_sort"] = pd.to_numeric(rows.get("expr_value"), errors="coerce").fillna(-1)
    rows["flavo_sort"] = pd.to_numeric(rows.get("FlavoProtein_score"), errors="coerce").fillna(0)
    return rows.sort_values(["rank_in_step", "flavo_sort", "expr_sort"], ascending=[True, False, False]).head(show_topn)


def _draw_pathway_on_axis(
    ax,
    pathway_id: str,
    step_candidates: pd.DataFrame,
    show_topn: int,
    has_counts: bool,
    count_transform: str,
    expression_summary: str,
    cmap,
    highlight_genes: set[str],
    title_fontsize: float = 15,
) -> None:
    templates = get_pathway_templates([pathway_id]).copy()
    templates["px"] = templates["x"].astype(float) * 2.25
    templates["py"] = templates["y"].astype(float) * 1.45
    norm = _pathway_norm(step_candidates, has_counts)

    ax.set_facecolor("white")
    ax.axis("off")
    title = f"{pathway_id}: {PATHWAY_NAMES.get(pathway_id, pathway_id)}"
    ax.text(
        0.01,
        0.99,
        title,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=title_fontsize,
        fontweight="bold",
        color="#1F2937",
    )
    ax.text(
        0.01,
        0.945,
        "Simplified pathway schematic; candidate prioritization only.",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=max(7, title_fontsize - 6),
        color="#6B7280",
    )

    for _, step in templates.iterrows():
        x = float(step["px"])
        y = float(step["py"])
        step_id = str(step["step_id"])
        rows = _step_rows(step_candidates, pathway_id, step_id, show_topn)

        # Metabolite flow layer.
        up_text = shorten_label(step["upstream_metabolite"], 18)
        down_text = shorten_label(step["downstream_metabolite"], 18)
        _draw_round_box(ax, x - 0.88, y + 0.40, up_text, METABOLITE_FILL, 1.36, 0.40, "#D1D5DB", fontsize=6.2)
        _draw_round_box(ax, x + 1.35, y + 0.40, down_text, METABOLITE_FILL, 1.36, 0.40, "#D1D5DB", fontsize=6.2)
        arrow_lw = 1.25
        if not rows.empty:
            top_score = float(pd.to_numeric(rows.iloc[0].get("PlotRankScore"), errors="coerce"))
            if np.isfinite(top_score):
                arrow_lw = 1.0 + 1.8 * min(max(top_score, 0), 1)
        arrow = FancyArrowPatch(
            (x - 0.18, y + 0.40),
            (x + 0.70, y + 0.40),
            arrowstyle="-|>",
            mutation_scale=12,
            lw=arrow_lw,
            color=ARROW_COLOR,
            zorder=1,
        )
        ax.add_patch(arrow)

        # Enzyme/reaction layer.
        _draw_round_box(
            ax,
            x + 0.23,
            y,
            str(step["step_label"]),
            REACTION_FILL,
            1.25,
            0.42,
            "#457B9D",
            lw=1.1,
            fontsize=7.5,
            text_color="#123047",
        )

        # Candidate layer.
        label = _candidate_label(rows, show_topn, has_counts)
        lines = max(1, label.count("\n") + 1)
        cand_h = min(1.05, 0.40 + 0.20 * lines)
        cand_w = 1.72 if show_topn <= 1 else 1.95
        face, edge, lw = _candidate_node_style(rows, has_counts, cmap, norm, highlight_genes)
        text_color = "#9CA3AF" if rows.empty else "#111827"
        _draw_round_box(
            ax,
            x + 0.23,
            y - 0.72,
            label,
            face,
            cand_w,
            cand_h,
            edge,
            lw=lw,
            fontsize=7.1 if show_topn <= 2 else 6.2,
            text_color=text_color,
        )
        ax.text(
            x + 0.23,
            y - 0.72 - cand_h / 2 - 0.15,
            str(step["enzyme_family"]),
            ha="center",
            va="top",
            fontsize=6.2,
            color="#4B5563",
        )

    xmin = float(templates["px"].min()) - 1.75
    xmax = float(templates["px"].max()) + 2.9
    ymin = float(templates["py"].min()) - 1.85
    ymax = float(templates["py"].max()) + 1.2
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(ymin, ymax)

    # Arrow and border legend.
    lx, ly = xmin + 0.2, ymin + 0.25
    ax.add_patch(FancyArrowPatch((lx, ly), (lx + 0.75, ly), arrowstyle="-|>", mutation_scale=12, lw=1.8, color=ARROW_COLOR))
    ax.text(lx + 0.85, ly, "reaction direction", va="center", ha="left", fontsize=7, color="#4B5563")
    _draw_round_box(ax, lx + 3.0, ly, "High", "#FFFFFF", 0.62, 0.28, "#111111", lw=1.5, fontsize=6.4)
    _draw_round_box(ax, lx + 3.75, ly, "Med", "#FFFFFF", 0.62, 0.28, "#666666", lw=1.0, fontsize=6.4)
    ax.text(lx + 4.35, ly, "confidence border", va="center", ha="left", fontsize=7, color="#4B5563")

    if has_counts and norm is not None:
        sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
        sm.set_array([])
        cbar = plt.colorbar(sm, ax=ax, fraction=0.025, pad=0.01)
        cbar.set_label(_expr_label(count_transform, expression_summary, has_counts), fontsize=8)
        cbar.ax.tick_params(labelsize=7)


def render_pathway(
    pathway_id: str,
    step_candidates: pd.DataFrame,
    outdir: str | Path,
    formats: list[str],
    show_topn: int,
    dpi: int,
    has_counts: bool,
    count_transform: str,
    expression_summary: str,
    prefix: str = "plot",
    palette: str | None = None,
    highlight_genes: set[str] | None = None,
) -> list[Path]:
    _setup_style()
    outdir = Path(outdir)
    templates = get_pathway_templates([pathway_id])
    if templates.empty:
        return []

    fig_width = max(12.5, float(templates["x"].max()) * 2.35 + 3.6)
    fig_height = max(6.0, float(templates["y"].max()) * 1.5 + 2.6)
    fig, ax = plt.subplots(figsize=(fig_width, fig_height), constrained_layout=True)
    cmap = make_cmap(palette)
    _draw_pathway_on_axis(
        ax,
        pathway_id,
        step_candidates,
        show_topn,
        has_counts,
        count_transform,
        expression_summary,
        cmap,
        highlight_genes or set(),
    )

    safe_name = PATHWAY_NAMES.get(pathway_id, pathway_id).lower().replace(" and ", "_").replace(" ", "_")
    paths = []
    for fmt in formats:
        outfile = outdir / f"{prefix}.{pathway_id}.{safe_name}.{fmt}"
        fig.savefig(outfile, dpi=dpi if fmt.lower() == "png" else None, bbox_inches="tight")
        paths.append(outfile)
    plt.close(fig)
    return paths


def render_combined_pathways(
    pathways: list[str],
    step_candidates: pd.DataFrame,
    outdir: str | Path,
    formats: list[str],
    show_topn: int,
    dpi: int,
    has_counts: bool,
    count_transform: str,
    expression_summary: str,
    prefix: str = "plot",
    palette: str | None = None,
    highlight_genes: set[str] | None = None,
) -> list[Path]:
    _setup_style()
    outdir = Path(outdir)
    cmap = make_cmap(palette)
    fig, axes = plt.subplots(2, 2, figsize=(20, 13.5), constrained_layout=True)
    axes = axes.flatten()
    for ax, pathway_id in zip(axes, pathways[:4]):
        _draw_pathway_on_axis(
            ax,
            pathway_id,
            step_candidates,
            show_topn,
            has_counts,
            count_transform,
            expression_summary,
            cmap,
            highlight_genes or set(),
            title_fontsize=12,
        )
    for ax in axes[len(pathways[:4]) :]:
        ax.axis("off")
    paths = []
    for fmt in formats:
        outfile = outdir / f"{prefix}.all_pathways.combined.{fmt}"
        fig.savefig(outfile, dpi=dpi if fmt.lower() == "png" else None, bbox_inches="tight")
        paths.append(outfile)
    plt.close(fig)
    return paths


def render_all_pathways(
    pathways: list[str],
    step_candidates: pd.DataFrame,
    outdir: str | Path,
    formats: list[str],
    show_topn: int,
    dpi: int,
    has_counts: bool,
    count_transform: str,
    expression_summary: str,
    prefix: str = "plot",
    palette: str | None = None,
    highlight_genes: set[str] | None = None,
    combined: bool = False,
) -> list[Path]:
    outputs = []
    for pathway_id in pathways:
        outputs.extend(
            render_pathway(
                pathway_id,
                step_candidates,
                outdir,
                formats,
                show_topn,
                dpi,
                has_counts,
                count_transform,
                expression_summary,
                prefix,
                palette,
                highlight_genes,
            )
        )
    if combined and pathways:
        outputs.extend(
            render_combined_pathways(
                pathways,
                step_candidates,
                outdir,
                formats,
                show_topn,
                dpi,
                has_counts,
                count_transform,
                expression_summary,
                prefix,
                palette,
                highlight_genes,
            )
        )
    return outputs
