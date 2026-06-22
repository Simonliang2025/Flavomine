"""CLI handler for pathway candidate prioritization and plotting."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from flavomine.plot_render import render_all_pathways
from flavomine.plot_score import parse_csv_list, prepare_plot_outputs


RANKED_COLUMNS = [
    "query_id",
    "gene_id_for_expression",
    "normalized_gene_id",
    "predicted_enzyme_family",
    "predicted_pathway_branch",
    "family_assignment_confidence",
    "FlavoProtein_score",
    "best_ref_id",
    "best_pident",
    "best_qcov",
    "best_scov",
    "best_evalue",
    "best_bitscore",
    "FlavoPlot_score_protein_only",
    "mean_count",
    "median_count",
    "max_count",
    "expr_value",
    "ExpressionScore",
    "FlavoPlot_score_combined",
    "FlavoPlot_final_score",
    "score_mode",
    "count_transform",
    "expression_summary_method",
    "expression_matched",
]

STEP_COLUMNS = [
    "pathway_id",
    "pathway_name",
    "step_id",
    "step_label",
    "enzyme_family",
    "pathway_branch",
    "query_id",
    "gene_id_for_expression",
    "predicted_enzyme_family",
    "predicted_pathway_branch",
    "family_assignment_confidence",
    "FlavoProtein_score",
    "FlavoPlot_final_score",
    "BranchMatchScore",
    "PlotRankScore",
    "rank_in_step",
    "mean_count",
    "expr_value",
    "ExpressionScore",
    "expression_matched",
    "duplicated_step_assignment",
    "isoform_collapsed",
]


def _write_tsv(df: pd.DataFrame, path: Path, columns: list[str] | None = None) -> None:
    out = df.copy()
    if columns is not None:
        for col in columns:
            if col not in out.columns:
                out[col] = pd.NA
        out = out[columns]
    out.to_csv(path, sep="\t", index=False)


def run_plot(args) -> None:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix
    formats = parse_csv_list(args.figure_format, ["pdf", "png"])

    outputs = prepare_plot_outputs(args)
    ranked = outputs["ranked_candidates"]
    step_candidates = outputs["step_candidates"]
    top_genes = outputs["top_genes"]
    summary = outputs["pathway_summary"]

    _write_tsv(ranked, outdir / f"{prefix}_ranked_candidates.tsv", RANKED_COLUMNS)
    _write_tsv(step_candidates, outdir / f"{prefix}_pathway_step_candidates.tsv", STEP_COLUMNS)
    _write_tsv(top_genes, outdir / f"{prefix}_top_pathway_genes.tsv", STEP_COLUMNS)
    _write_tsv(summary, outdir / f"{prefix}_pathway_summary.tsv")

    unmapped = outputs["unmapped_candidates"]
    if not unmapped.empty:
        _write_tsv(unmapped, outdir / f"{prefix}_unmapped_candidates.tsv")
    if args.keep_all_candidates:
        _write_tsv(ranked, outdir / f"{prefix}_all_retained_candidates.tsv", RANKED_COLUMNS)
    if outputs["expression_summary"] is not None:
        _write_tsv(outputs["expression_summary"], outdir / f"{prefix}_expression_summary.tsv")

    figure_paths = render_all_pathways(
        outputs["pathways"],
        step_candidates,
        outdir,
        formats,
        args.show_topn,
        args.dpi,
        has_counts=args.counts is not None,
        count_transform=args.count_transform,
        expression_summary=args.expression_summary,
        prefix="plot",
        palette=args.palette,
        highlight_genes=set(parse_csv_list(args.highlight_genes, [])),
        combined=args.combined_figure,
    )

    log_lines = [
        "FlavoMine plot log",
        f"family_assignment: {args.family_assignment}",
        f"counts: {args.counts or 'not provided'}",
        f"metadata: {args.meta or 'not provided'}",
        f"outdir: {args.outdir}",
        f"candidates_read: {outputs['raw_count']}",
        f"candidates_retained_after_filters: {outputs['retained_count']}",
        f"matched_expression_candidates: {outputs['matched_expression_count']}",
        f"pathways: {','.join(outputs['pathways'])}",
        f"score_mode: {outputs['score_mode']}",
        f"count_transform: {args.count_transform}",
        f"expression_summary: {args.expression_summary}",
        f"topn: {args.topn}",
        f"show_topn: {args.show_topn}",
        f"palette: {args.palette or 'default'}",
        f"highlight_genes: {args.highlight_genes or 'none'}",
        f"combined_figure: {args.combined_figure}",
        "figures:",
    ]
    log_lines.extend([f"  {path.name}" for path in figure_paths])
    log_lines.append("warnings:")
    if outputs["warnings"]:
        log_lines.extend([f"  WARNING: {message}" for message in outputs["warnings"]])
    else:
        log_lines.append("  none")
    (outdir / f"{prefix}_log.txt").write_text("\n".join(log_lines) + "\n", encoding="utf-8")
