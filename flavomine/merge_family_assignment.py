#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import pandas as pd
import numpy as np


def assign_family_confidence(row):
    score = row.get("FlavoProtein_score", 0)
    pident = row.get("best_pident", 0)
    qcov = row.get("best_qcov", 0)
    scov = row.get("best_scov", 0)
    evalue = row.get("best_evalue", 1)

    if pd.isna(pident):
        return "No_family_hit"

    if score >= 0.95 and pident >= 50 and qcov >= 0.5:
        return "High"

    if score >= 0.90 and pident >= 40 and qcov >= 0.4:
        return "Medium"

    if score >= 0.80 and pident >= 30 and qcov >= 0.3:
        return "Low"

    return "Weak"


def main():
    parser = argparse.ArgumentParser(
        description="Merge FlavoMine protein prediction with DIAMOND-based enzyme family assignment."
    )
    parser.add_argument("--flavomine-pred", required=True)
    parser.add_argument("--diamond", required=True)
    parser.add_argument("--ref-meta", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--score-threshold", type=float, default=0.95)
    args = parser.parse_args()

    pred = pd.read_csv(args.flavomine_pred, sep="\t", dtype=str)
    meta = pd.read_csv(args.ref_meta, sep="\t", dtype=str)

    pred = pred.rename(columns={
        "protein_id": "query_id",
        "FlavoProtein_score": "FlavoProtein_score"
    })

    if "query_id" not in pred.columns:
        raise RuntimeError("Prediction table must contain protein_id or query_id.")

    if "FlavoProtein_score" not in pred.columns:
        raise RuntimeError("Prediction table must contain FlavoProtein_score.")

    pred["FlavoProtein_score"] = pred["FlavoProtein_score"].astype(float)

    cols = [
        "query_id", "ref_id", "pident", "aln_length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"
    ]

    dia = pd.read_csv(args.diamond, sep="\t", names=cols, dtype=str)

    if dia.shape[0] > 0:
        for c in ["pident", "aln_length", "evalue", "bitscore", "qlen", "slen"]:
            dia[c] = dia[c].astype(float)

        dia["qcov"] = dia["aln_length"] / dia["qlen"]
        dia["scov"] = dia["aln_length"] / dia["slen"]

        dia = dia.sort_values(
            ["query_id", "bitscore", "pident", "qcov"],
            ascending=[True, False, False, False]
        )

        best = dia.groupby("query_id", as_index=False).first()

        best = best.rename(columns={
            "ref_id": "best_ref_id",
            "pident": "best_pident",
            "aln_length": "best_aln_length",
            "evalue": "best_evalue",
            "bitscore": "best_bitscore",
            "qcov": "best_qcov",
            "scov": "best_scov"
        })

        best = best.merge(
            meta.rename(columns={"ref_id": "best_ref_id"}),
            on="best_ref_id",
            how="left"
        )

        best = best.rename(columns={
            "enzyme_family": "predicted_enzyme_family",
            "pathway_branch": "predicted_pathway_branch",
            "source": "best_ref_source",
            "label": "best_ref_label"
        })

    else:
        best = pd.DataFrame(columns=[
            "query_id", "best_ref_id", "best_pident", "best_aln_length",
            "best_evalue", "best_bitscore", "best_qcov", "best_scov",
            "predicted_enzyme_family", "predicted_pathway_branch",
            "best_ref_source", "best_ref_label"
        ])

    out = pred.merge(best, on="query_id", how="left")

    numeric_cols = [
        "best_pident", "best_qcov", "best_scov", "best_evalue",
        "best_bitscore", "best_aln_length"
    ]

    for c in numeric_cols:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")

    out["FlavoMine_candidate_score_ge_threshold"] = (
        out["FlavoProtein_score"] >= args.score_threshold
    ).map({True: "yes", False: "no"})

    out["family_assignment_confidence"] = out.apply(assign_family_confidence, axis=1)

    out["predicted_enzyme_family"] = out["predicted_enzyme_family"].fillna("Unassigned")
    out["predicted_pathway_branch"] = out["predicted_pathway_branch"].fillna("Unassigned")
    out["best_ref_id"] = out["best_ref_id"].fillna("NA")

    out = out.sort_values(
        ["FlavoProtein_score", "family_assignment_confidence", "best_bitscore"],
        ascending=[False, True, False]
    )

    out.to_csv(args.out, sep="\t", index=False)

    summary = (
        out[out["FlavoMine_candidate_score_ge_threshold"] == "yes"]
        .groupby(["predicted_enzyme_family", "predicted_pathway_branch"], dropna=False)
        .size()
        .reset_index(name="n_candidates")
        .sort_values("n_candidates", ascending=False)
    )

    summary_out = args.out.replace(".tsv", ".family_summary.tsv")
    summary.to_csv(summary_out, sep="\t", index=False)

    print(f"[INFO] total proteins: {out.shape[0]}")
    print(f"[INFO] candidates score >= {args.score_threshold}: {(out['FlavoMine_candidate_score_ge_threshold'] == 'yes').sum()}")
    print(f"[SAVE] {args.out}")
    print(f"[SAVE] {summary_out}")


if __name__ == "__main__":
    main()
