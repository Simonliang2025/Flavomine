"""Scoring and table preparation for `flavomine plot`."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

from flavomine.pathway_templates import get_pathway_templates
from flavomine.utils_ids import normalize_gene_id


CONFIDENCE_SCORE = {"High": 1.0, "Medium": 0.7, "Low": 0.4}
CONFIDENCE_ORDER = {"Low": 1, "Medium": 2, "High": 3}


@dataclass
class PlotWarnings:
    messages: list[str] = field(default_factory=list)

    def warn(self, message: str) -> None:
        self.messages.append(message)


def parse_csv_list(value: str | None, default: Iterable[str]) -> list[str]:
    if not value:
        return list(default)
    return [item.strip() for item in value.split(",") if item.strip()]


def read_family_assignment(path: str | Path, warnings: PlotWarnings) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = [
        "query_id",
        "FlavoProtein_score",
        "predicted_enzyme_family",
        "predicted_pathway_branch",
        "family_assignment_confidence",
    ]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required family-assignment columns: {', '.join(missing)}")

    for col in ["best_ref_id", "best_pident", "best_qcov", "best_scov", "best_evalue", "best_bitscore"]:
        if col not in df.columns:
            df[col] = np.nan
            warnings.warn(f"Optional column missing and filled with NA: {col}")

    df["query_id"] = df["query_id"].astype(str)
    if "gene_id" in df.columns:
        df["gene_id_for_expression"] = df["gene_id"].fillna("").astype(str)
        df.loc[df["gene_id_for_expression"] == "", "gene_id_for_expression"] = df["query_id"]
    else:
        df["gene_id_for_expression"] = df["query_id"]
    df["normalized_gene_id"] = df["gene_id_for_expression"].map(normalize_gene_id)
    df["query_normalized_gene_id"] = df["query_id"].map(normalize_gene_id)

    numeric_cols = ["FlavoProtein_score", "best_pident", "best_qcov", "best_scov", "best_bitscore"]
    for col in numeric_cols:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def _clean_cov(series: pd.Series) -> pd.Series:
    values = pd.to_numeric(series, errors="coerce").fillna(0)
    values = np.where(values > 1, values / 100.0, values)
    return pd.Series(values, index=series.index).clip(0, 1)


def add_protein_scores(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    out["FlavoProteinScore"] = pd.to_numeric(out["FlavoProtein_score"], errors="coerce").fillna(0).clip(0, 1)
    out["ConfidenceScore"] = out["family_assignment_confidence"].map(CONFIDENCE_SCORE).fillna(0.2)
    out["PidentScore"] = (pd.to_numeric(out["best_pident"], errors="coerce").fillna(0) / 100.0).clip(0, 1)
    out["QcovScore"] = _clean_cov(out["best_qcov"])
    out["ScovScore"] = _clean_cov(out["best_scov"])
    out["FlavoPlot_score_protein_only"] = (
        0.55 * out["FlavoProteinScore"]
        + 0.15 * out["ConfidenceScore"]
        + 0.10 * out["PidentScore"]
        + 0.10 * out["QcovScore"]
        + 0.10 * out["ScovScore"]
    )
    return out


def read_counts(path: str | Path, warnings: PlotWarnings) -> tuple[pd.DataFrame, list[str]]:
    counts = pd.read_csv(path, sep="\t", comment="#")
    if counts.empty:
        raise ValueError(f"Counts file is empty: {path}")

    feature_cols = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    if all(col in counts.columns for col in feature_cols):
        gene_col = "Geneid"
        sample_cols = list(counts.columns[counts.columns.get_loc("Length") + 1 :])
    else:
        gene_col = counts.columns[0]
        sample_cols = list(counts.columns[1:])

    numeric_sample_cols = []
    for col in sample_cols:
        converted = pd.to_numeric(counts[col], errors="coerce")
        if converted.notna().any():
            if converted.isna().any():
                warnings.warn(f"Non-numeric or missing values in count column '{col}' were set to 0.")
            converted = converted.fillna(0)
            if (converted < 0).any():
                warnings.warn(f"Negative values in count column '{col}' were set to 0.")
                converted = converted.clip(lower=0)
            counts[col] = converted
            numeric_sample_cols.append(col)
        else:
            warnings.warn(f"Ignored non-numeric count column: {col}")

    if not numeric_sample_cols:
        raise ValueError("No numeric sample columns were found in the counts file.")

    out = counts[[gene_col] + numeric_sample_cols].copy()
    out = out.rename(columns={gene_col: "counts_gene_id"})
    out["counts_gene_id"] = out["counts_gene_id"].astype(str)
    out["counts_normalized_gene_id"] = out["counts_gene_id"].map(normalize_gene_id)
    return out, numeric_sample_cols


def apply_metadata(
    counts: pd.DataFrame,
    sample_cols: list[str],
    meta_path: str | Path | None,
    warnings: PlotWarnings,
) -> list[str]:
    if meta_path is None:
        return sample_cols
    meta = pd.read_csv(meta_path, sep="\t")
    if "sample_id" not in meta.columns:
        warnings.warn("Metadata file lacks sample_id column; all count columns are used.")
        return sample_cols
    matched = [sample for sample in meta["sample_id"].astype(str) if sample in sample_cols]
    unmatched_meta = sorted(set(meta["sample_id"].astype(str)) - set(sample_cols))
    unmatched_counts = sorted(set(sample_cols) - set(matched))
    if unmatched_meta:
        warnings.warn(f"Metadata samples not present in counts: {', '.join(unmatched_meta)}")
    if unmatched_counts:
        warnings.warn(f"Count columns not used because they are absent from metadata: {', '.join(unmatched_counts)}")
    if not matched:
        warnings.warn("No metadata samples matched count columns; all count columns are used.")
        return sample_cols
    return matched


def attach_expression(
    candidates: pd.DataFrame,
    counts_path: str | Path | None,
    meta_path: str | Path | None,
    transform: str,
    summary_method: str,
    warnings: PlotWarnings,
) -> tuple[pd.DataFrame, pd.DataFrame | None, int]:
    out = candidates.copy()
    for col in ["mean_count", "median_count", "max_count", "expr_value", "ExpressionScore"]:
        out[col] = np.nan
    out["expression_matched"] = False

    if counts_path is None:
        out["ExpressionScore"] = 0.0
        return out, None, 0

    counts, sample_cols = read_counts(counts_path, warnings)
    sample_cols = apply_metadata(counts, sample_cols, meta_path, warnings)
    counts["mean_count"] = counts[sample_cols].mean(axis=1)
    counts["median_count"] = counts[sample_cols].median(axis=1)
    counts["max_count"] = counts[sample_cols].max(axis=1)
    selected = f"{summary_method}_count"
    if transform == "raw":
        counts["expr_value"] = counts[selected]
    elif transform == "log2":
        counts["expr_value"] = np.log2(counts[selected] + 1)
    else:
        counts["expr_value"] = np.log10(counts[selected] + 1)

    direct_gene = counts.set_index("counts_gene_id")
    norm_gene = counts.drop_duplicates("counts_normalized_gene_id").set_index("counts_normalized_gene_id")

    def match_row(row):
        for key in [row.get("gene_id_for_expression"), row.get("query_id")]:
            if key in direct_gene.index:
                return direct_gene.loc[key]
        for key in [row.get("normalized_gene_id"), row.get("query_normalized_gene_id")]:
            if key in norm_gene.index:
                return norm_gene.loc[key]
        return None

    matched = 0
    for idx, row in out.iterrows():
        hit = match_row(row)
        if hit is None:
            continue
        matched += 1
        out.loc[idx, ["mean_count", "median_count", "max_count", "expr_value"]] = [
            hit["mean_count"],
            hit["median_count"],
            hit["max_count"],
            hit["expr_value"],
        ]
        out.loc[idx, "expression_matched"] = True

    if matched == 0:
        warnings.warn("Counts were provided, but no candidate gene IDs matched the expression matrix.")
        out["ExpressionScore"] = 0.0
    else:
        values = out.loc[out["expression_matched"], "expr_value"].astype(float)
        lower = np.percentile(values, 5)
        upper = np.percentile(values, 95)
        if upper == lower:
            out.loc[out["expression_matched"], "ExpressionScore"] = 0.5
        else:
            scores = (out.loc[out["expression_matched"], "expr_value"].astype(float) - lower) / (upper - lower)
            out.loc[out["expression_matched"], "ExpressionScore"] = scores.clip(0, 1)
        out.loc[~out["expression_matched"], "ExpressionScore"] = 0.0

    expr_summary = out[
        [
            "gene_id_for_expression",
            "mean_count",
            "median_count",
            "max_count",
            "expr_value",
            "ExpressionScore",
            "expression_matched",
        ]
    ].drop_duplicates("gene_id_for_expression")
    return out, expr_summary, matched


def add_final_scores(df: pd.DataFrame, score_mode: str, transform: str, summary_method: str) -> pd.DataFrame:
    out = df.copy()
    out["FlavoPlot_score_combined"] = (
        0.45 * out["FlavoProteinScore"]
        + 0.10 * out["ConfidenceScore"]
        + 0.10 * out["PidentScore"]
        + 0.10 * out["QcovScore"]
        + 0.10 * out["ScovScore"]
        + 0.15 * out["ExpressionScore"].fillna(0)
    )
    if score_mode == "combined":
        out["FlavoPlot_final_score"] = out["FlavoPlot_score_combined"]
    else:
        out["FlavoPlot_final_score"] = out["FlavoPlot_score_protein_only"]
    out["score_mode"] = score_mode
    out["count_transform"] = transform
    out["expression_summary_method"] = summary_method
    return out


def filter_candidates(df: pd.DataFrame, min_score: float, min_confidence: str, pathways: list[str]) -> tuple[pd.DataFrame, pd.DataFrame]:
    templates = get_pathway_templates(pathways)
    families = set(templates["enzyme_family"].astype(str))
    confidence_min = CONFIDENCE_ORDER[min_confidence]
    with_conf = df["family_assignment_confidence"].map(CONFIDENCE_ORDER).fillna(0) >= confidence_min
    with_score = pd.to_numeric(df["FlavoProtein_score"], errors="coerce").fillna(0) >= min_score
    with_family = df["predicted_enzyme_family"].astype(str).isin(families)
    retained = df[with_conf & with_score & with_family].copy()
    unmapped = df[with_conf & with_score & ~with_family].copy()
    return retained, unmapped


def _branch_score(candidate_branch: object, template_branch: object) -> float:
    cand = "" if pd.isna(candidate_branch) else str(candidate_branch)
    temp = "" if pd.isna(template_branch) else str(template_branch)
    if cand and temp and cand == temp:
        return 1.0
    if not cand or cand.lower() in {"unknown", "general", "nan"}:
        return 0.7
    if temp and ("generic" in temp or "core" in temp):
        return 0.7
    return 0.5


def assign_candidates_to_steps(candidates: pd.DataFrame, pathways: list[str]) -> pd.DataFrame:
    templates = get_pathway_templates(pathways)
    rows = []
    for _, step in templates.iterrows():
        step_hits = candidates[candidates["predicted_enzyme_family"].astype(str) == str(step["enzyme_family"])]
        for _, cand in step_hits.iterrows():
            branch_score = _branch_score(cand.get("predicted_pathway_branch"), step.get("pathway_branch"))
            rows.append({**step.to_dict(), **cand.to_dict(), "BranchMatchScore": branch_score})
    if not rows:
        cols = list(templates.columns) + list(candidates.columns) + ["BranchMatchScore", "PlotRankScore", "rank_in_step", "duplicated_step_assignment"]
        return pd.DataFrame(columns=list(dict.fromkeys(cols)))

    out = pd.DataFrame(rows)
    out["duplicated_step_assignment"] = out.groupby("query_id")["step_id"].transform("nunique") > 1
    out["PlotRankScore"] = 0.90 * out["FlavoPlot_final_score"].astype(float) + 0.10 * out["BranchMatchScore"].astype(float)
    out["StepRankExpression"] = pd.to_numeric(out.get("expr_value"), errors="coerce").fillna(-1)
    out["StepRankFlavoProtein"] = pd.to_numeric(out.get("FlavoProtein_score"), errors="coerce").fillna(0)

    out = out.sort_values(
        ["pathway_id", "step_id", "gene_id_for_expression", "StepRankFlavoProtein", "StepRankExpression", "PlotRankScore"],
        ascending=[True, True, True, False, False, False],
    )
    out["isoform_collapsed"] = out.duplicated(["pathway_id", "step_id", "gene_id_for_expression"], keep="first")
    top_base = out[~out["isoform_collapsed"]].copy()
    top_base = top_base.sort_values(
        ["pathway_id", "step_id", "StepRankFlavoProtein", "StepRankExpression", "BranchMatchScore", "PlotRankScore"],
        ascending=[True, True, False, False, False, False],
    )
    top_base["rank_in_step"] = top_base.groupby(["pathway_id", "step_id"]).cumcount() + 1
    out = out.merge(
        top_base[["pathway_id", "step_id", "query_id", "rank_in_step"]],
        on=["pathway_id", "step_id", "query_id"],
        how="left",
    )
    return out.sort_values(["pathway_id", "display_order", "rank_in_step", "PlotRankScore"], ascending=[True, True, True, False])


def make_summary(step_candidates: pd.DataFrame, pathways: list[str], topn: int) -> pd.DataFrame:
    templates = get_pathway_templates(pathways)
    rows = []
    usable = step_candidates[step_candidates["rank_in_step"].notna()].copy()
    usable["rank_in_step"] = pd.to_numeric(usable["rank_in_step"], errors="coerce")
    for _, step in templates.iterrows():
        subset = usable[(usable["pathway_id"] == step["pathway_id"]) & (usable["step_id"] == step["step_id"])]
        subset = subset[subset["rank_in_step"] <= topn].sort_values("rank_in_step")
        top1 = subset.head(1)
        rows.append(
            {
                **step.to_dict(),
                "n_candidates": int(subset["query_id"].nunique()),
                "top1_query_id": "" if top1.empty else top1.iloc[0]["query_id"],
                "top1_gene_id": "" if top1.empty else top1.iloc[0]["gene_id_for_expression"],
                "top1_score": np.nan if top1.empty else top1.iloc[0]["PlotRankScore"],
                "top1_expression_value": np.nan if top1.empty else top1.iloc[0].get("expr_value", np.nan),
                "topN_query_ids": ";".join(subset["query_id"].astype(str)),
                "topN_gene_ids": ";".join(subset["gene_id_for_expression"].astype(str)),
                "topN_scores": ";".join(subset["PlotRankScore"].round(4).astype(str)),
                "has_candidate": not subset.empty,
            }
        )
    return pd.DataFrame(rows)


def prepare_plot_outputs(args) -> dict[str, object]:
    warnings = PlotWarnings()
    pathways = parse_csv_list(args.pathways, ["map00941", "map00942", "map00943", "map00944"])
    score_mode = args.score_mode
    if score_mode == "auto":
        score_mode = "combined" if args.counts else "protein_only"

    raw = read_family_assignment(args.family_assignment, warnings)
    scored = add_protein_scores(raw)
    retained, unmapped = filter_candidates(scored, args.min_score, args.min_confidence, pathways)
    retained, expr_summary, matched = attach_expression(
        retained,
        args.counts,
        args.meta,
        args.count_transform,
        args.expression_summary,
        warnings,
    )
    retained = add_final_scores(retained, score_mode, args.count_transform, args.expression_summary)
    retained = retained.sort_values("FlavoPlot_final_score", ascending=False)

    step_candidates = assign_candidates_to_steps(retained, pathways)
    top_genes = step_candidates[pd.to_numeric(step_candidates.get("rank_in_step"), errors="coerce") <= args.topn].copy()
    summary = make_summary(step_candidates, pathways, args.topn)

    return {
        "warnings": warnings.messages,
        "pathways": pathways,
        "score_mode": score_mode,
        "raw_count": len(raw),
        "retained_count": len(retained),
        "matched_expression_count": matched,
        "ranked_candidates": retained,
        "unmapped_candidates": unmapped,
        "expression_summary": expr_summary,
        "step_candidates": step_candidates,
        "top_genes": top_genes,
        "pathway_summary": summary,
    }
