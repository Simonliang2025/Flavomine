#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
FlavoMine assign-family module

Purpose
-------
Assign enzyme family / pathway branch to FlavoMine protein candidates
using DIAMOND best hits against a curated positive flavonoid enzyme
reference database.

Main features
-------------
1. Automatically sanitize protein FASTA before DIAMOND:
   - Non-standard amino acid characters, including '.', '-', '*',
     spaces and other symbols, are replaced by 'X'.
   - FASTA headers are preserved.
   - A replacement report is generated.

2. DIAMOND best-hit family assignment:
   - query_id -> best_ref_id
   - predicted_enzyme_family
   - predicted_pathway_branch
   - best_pident / best_qcov / best_scov / best_evalue / best_bitscore

3. qcov/scov are clipped to <= 1.0 to avoid coverage values >1 caused
   by alignment length / coordinate edge cases.

Outputs
-------
flavomine_family_reference.diamond.tsv
flavomine_family_assignment.tsv
flavomine_family_assignment.high_confidence.tsv
flavomine_family_summary.tsv
flavomine_assign_family.log
flavomine_assign_family.sanitized.fasta
flavomine_assign_family.sanitize_report.tsv
"""

import argparse
import os
import shutil
import subprocess
import pandas as pd

from flavomine.paths import default_family_db_prefix, default_family_metadata


# ============================================================
# Basic utilities
# ============================================================

def run_cmd(cmd, log_file=None):
    msg = "[CMD] " + " ".join(cmd)
    print(msg)

    if log_file:
        with open(log_file, "a", encoding="utf-8") as log:
            log.write(msg + "\n")
            log.flush()
            subprocess.run(cmd, stdout=log, stderr=log, check=True)
    else:
        subprocess.run(cmd, check=True)


def infer_prediction_id_column(df):
    # Current protein output includes both names; legacy tables may have only one.
    if "query_id" in df and "protein_id" in df:
        if not df["query_id"].equals(df["protein_id"]):
            raise ValueError("Conflicting query_id and protein_id in prediction table")
    for c in ["query_id", "protein_id", "clean_id", "id", "sequence_id"]:
        if c in df.columns:
            return c

    raise RuntimeError(
        "Cannot detect protein ID column in prediction table. "
        "Expected one of: protein_id, query_id, clean_id, id, sequence_id"
    )


def infer_score_column(df):
    for c in ["FlavoProtein_score", "prob_positive", "score", "prediction_score"]:
        if c in df.columns:
            return c

    raise RuntimeError(
        "Cannot detect score column in prediction table. "
        "Expected one of: FlavoProtein_score, prob_positive, score, prediction_score"
    )


# ============================================================
# FASTA sanitization
# ============================================================

def sanitize_protein_fasta(in_fasta, out_fasta, report_tsv):
    """
    Replace non-standard protein characters with X.

    Standard allowed set:
      20 canonical amino acids + X + B/Z/U/O

    This handles DIAMOND errors such as:
      Invalid character (.) in sequence

    Headers are preserved exactly.
    """

    valid = set("ACDEFGHIKLMNPQRSTVWYXBZUO")

    n_seq = 0
    n_changed_seq = 0
    n_changed_char = 0

    current_id = None
    changed_in_current = 0

    with open(in_fasta, "r", encoding="utf-8", errors="ignore") as fin, \
         open(out_fasta, "w", encoding="utf-8") as fout, \
         open(report_tsv, "w", encoding="utf-8") as rep:

        rep.write("protein_id\tinvalid_char\tcount\n")

        for raw in fin:
            line = raw.rstrip("\n")

            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None and changed_in_current > 0:
                    n_changed_seq += 1

                current_id = line[1:].split()[0]
                changed_in_current = 0
                n_seq += 1
                fout.write(line + "\n")
                continue

            seq = line.strip().upper()

            counts = {}
            cleaned_chars = []

            for ch in seq:
                if ch in valid:
                    cleaned_chars.append(ch)
                else:
                    cleaned_chars.append("X")
                    counts[ch] = counts.get(ch, 0) + 1
                    changed_in_current += 1
                    n_changed_char += 1

            for ch, cnt in counts.items():
                rep.write(f"{current_id}\t{ch}\t{cnt}\n")

            cleaned = "".join(cleaned_chars)

            for i in range(0, len(cleaned), 60):
                fout.write(cleaned[i:i + 60] + "\n")

        if current_id is not None and changed_in_current > 0:
            n_changed_seq += 1

    return {
        "n_seq": n_seq,
        "n_changed_seq": n_changed_seq,
        "n_changed_char": n_changed_char,
        "sanitized_fasta": out_fasta,
        "sanitize_report": report_tsv,
    }


# ============================================================
# Confidence rules
# ============================================================

def confidence_tier(score):
    try:
        score = float(score)
    except Exception:
        return "Unknown"

    if score >= 0.98:
        return "Very_high"
    if score >= 0.95:
        return "High"
    if score >= 0.90:
        return "Medium"
    if score >= 0.80:
        return "Low"
    return "Unlikely"


def assign_family_confidence(row):
    score = row.get("FlavoProtein_score", 0)
    pident = row.get("best_pident", 0)
    qcov = row.get("best_qcov", 0)
    scov = row.get("best_scov", 0)

    try:
        score = float(score)
    except Exception:
        score = 0

    if pd.isna(pident):
        return "No_family_hit"

    try:
        pident = float(pident)
        qcov = float(qcov)
        scov = float(scov)
    except Exception:
        return "No_family_hit"

    # High confidence:
    #   high FlavoProtein score + strong homology evidence
    if score >= 0.95 and pident >= 50 and qcov >= 0.50:
        return "High"

    # Medium confidence:
    #   slightly relaxed PLM score and alignment evidence
    if score >= 0.90 and pident >= 40 and qcov >= 0.40:
        return "Medium"

    # Low confidence:
    #   weak but potentially informative family hit
    if score >= 0.80 and pident >= 30 and qcov >= 0.30:
        return "Low"

    return "Weak"


# ============================================================
# Main
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Assign enzyme family/pathway branch to FlavoMine protein "
            "candidates using DIAMOND best hits."
        )
    )

    parser.add_argument(
        "--fasta",
        required=True,
        help="Input protein FASTA used for FlavoMine prediction."
    )

    parser.add_argument(
        "--pred",
        required=True,
        help="FlavoMine protein prediction table."
    )

    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory."
    )

    parser.add_argument(
        "--family-db",
        default=None,
        help="DIAMOND database prefix or .dmnd file for family reference."
    )

    parser.add_argument(
        "--ref-meta",
        default=None,
        help="Reference metadata TSV with ref_id, enzyme_family, pathway_branch."
    )

    parser.add_argument(
        "--threshold",
        type=float,
        default=0.95,
        help="FlavoProtein_score threshold for candidate table. Default: 0.95"
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="DIAMOND CPU threads. Default: 8"
    )

    parser.add_argument(
        "--diamond",
        default="diamond",
        help="Path to DIAMOND executable. Default: diamond"
    )

    parser.add_argument(
        "--evalue",
        default="1e-5",
        help="DIAMOND e-value cutoff. Default: 1e-5"
    )

    parser.add_argument(
        "--max-target-seqs",
        type=int,
        default=5,
        help="Maximum target sequences reported by DIAMOND. Default: 5"
    )

    parser.add_argument(
        "--disable-sanitize",
        action="store_true",
        help=(
            "Disable FASTA sanitization. By default, invalid amino acid "
            "characters are replaced by X before DIAMOND."
        )
    )

    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    log_file = os.path.join(args.outdir, "flavomine_assign_family.log")

    with open(log_file, "a", encoding="utf-8") as log:
        log.write("============================================================\n")
        log.write("[FlavoMine assign-family]\n")
        log.write("============================================================\n")
        log.write(f"[INPUT_FASTA] {args.fasta}\n")
        log.write(f"[PRED]        {args.pred}\n")
        log.write(f"[OUTDIR]      {args.outdir}\n")
        log.write(f"[THRESHOLD]   {args.threshold}\n")

    # --------------------------------------------------------
    # Resolve default family reference paths
    # --------------------------------------------------------

    if args.family_db is None:
        args.family_db = str(default_family_db_prefix())

    if args.ref_meta is None:
        args.ref_meta = str(default_family_metadata())

    if not os.path.exists(args.fasta):
        raise RuntimeError(f"Input FASTA not found: {args.fasta}")

    if not os.path.exists(args.pred):
        raise RuntimeError(f"Prediction table not found: {args.pred}")

    if not os.path.exists(args.ref_meta):
        raise RuntimeError(f"Reference metadata not found: {args.ref_meta}")

    db_path = args.family_db

    if db_path.endswith(".dmnd"):
        db_prefix = db_path[:-5]
        db_dmnd = db_path
    else:
        db_prefix = db_path
        db_dmnd = db_path + ".dmnd"

    if not os.path.exists(db_dmnd):
        raise RuntimeError(
            f"DIAMOND family DB not found: {db_dmnd}\n"
            "Please build it first with flavomine build-family-reference "
            "or provide --family-db."
        )

    if shutil.which(args.diamond) is None:
        raise RuntimeError(
            "DIAMOND executable not found in PATH:\n"
            f"  {args.diamond}\n"
            "Install DIAMOND, for example:\n"
            "  conda install -c conda-forge -c bioconda diamond\n"
            "or pass --diamond /path/to/diamond."
        )

    # --------------------------------------------------------
    # Sanitize input FASTA for DIAMOND
    # --------------------------------------------------------

    if args.disable_sanitize:
        diamond_fasta = args.fasta
        print("[INFO] FASTA sanitization disabled.")
        with open(log_file, "a", encoding="utf-8") as log:
            log.write("[SANITIZE] disabled\n")
    else:
        sanitized_fasta = os.path.join(
            args.outdir,
            "flavomine_assign_family.sanitized.fasta"
        )

        sanitize_report = os.path.join(
            args.outdir,
            "flavomine_assign_family.sanitize_report.tsv"
        )

        stats = sanitize_protein_fasta(
            args.fasta,
            sanitized_fasta,
            sanitize_report
        )

        diamond_fasta = sanitized_fasta

        print(f"[INFO] FASTA sequences: {stats['n_seq']}")
        print(f"[INFO] Sequences with replaced characters: {stats['n_changed_seq']}")
        print(f"[INFO] Total replaced characters: {stats['n_changed_char']}")
        print(f"[SAVE] {sanitized_fasta}")
        print(f"[SAVE] {sanitize_report}")

        with open(log_file, "a", encoding="utf-8") as log:
            log.write(f"[SANITIZE] enabled\n")
            log.write(f"[SANITIZED_FASTA] {sanitized_fasta}\n")
            log.write(f"[SANITIZE_REPORT] {sanitize_report}\n")
            log.write(f"[SANITIZE_N_SEQ] {stats['n_seq']}\n")
            log.write(f"[SANITIZE_CHANGED_SEQ] {stats['n_changed_seq']}\n")
            log.write(f"[SANITIZE_CHANGED_CHAR] {stats['n_changed_char']}\n")

    # --------------------------------------------------------
    # Run DIAMOND
    # --------------------------------------------------------

    diamond_out = os.path.join(
        args.outdir,
        "flavomine_family_reference.diamond.tsv"
    )

    cmd = [
        args.diamond,
        "blastp",
        "-q", diamond_fasta,
        "-d", db_prefix,
        "-o", diamond_out,
        "-f", "6",
        "qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen",
        "--max-target-seqs", str(args.max_target_seqs),
        "--evalue", str(args.evalue),
        "--threads", str(args.threads)
    ]

    try:
        run_cmd(cmd, log_file=log_file)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(
            "DIAMOND failed. Please inspect log file:\n"
            f"  {log_file}\n"
            "Common reasons:\n"
            "  1) Invalid FASTA characters if --disable-sanitize was used;\n"
            "  2) Incompatible DIAMOND version for qlen/slen fields;\n"
            "  3) Missing or corrupted DIAMOND database.\n"
        ) from e

    # --------------------------------------------------------
    # Read prediction and metadata
    # --------------------------------------------------------

    pred = pd.read_csv(args.pred, sep="\t", dtype=str)
    meta = pd.read_csv(args.ref_meta, sep="\t", dtype=str)

    id_col = infer_prediction_id_column(pred)
    score_col = infer_score_column(pred)

    pred = pred.rename(
        columns={
            id_col: "query_id",
            score_col: "FlavoProtein_score"
        }
    )

    pred["query_id"] = pred["query_id"].astype(str)
    pred["FlavoProtein_score"] = pd.to_numeric(
        pred["FlavoProtein_score"],
        errors="coerce"
    )

    pred["FlavoMine_confidence_tier"] = pred["FlavoProtein_score"].apply(
        confidence_tier
    )

    # --------------------------------------------------------
    # Read DIAMOND output
    # --------------------------------------------------------

    dia_cols = [
        "query_id", "ref_id", "pident", "aln_length", "mismatch", "gapopen",
        "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen", "slen"
    ]

    if not os.path.exists(diamond_out) or os.path.getsize(diamond_out) == 0:
        dia = pd.DataFrame(columns=dia_cols)
    else:
        dia = pd.read_csv(
            diamond_out,
            sep="\t",
            names=dia_cols,
            dtype=str
        )

    if dia.shape[0] > 0:
        numeric_cols = [
            "pident", "aln_length", "mismatch", "gapopen",
            "qstart", "qend", "sstart", "send",
            "evalue", "bitscore", "qlen", "slen"
        ]

        for c in numeric_cols:
            dia[c] = pd.to_numeric(dia[c], errors="coerce")

        # Coverage values are clipped to <= 1.0.
        # This avoids biologically impossible qcov/scov > 1 caused by
        # alignment length / coordinate edge cases.
        dia["qcov"] = (dia["aln_length"] / dia["qlen"]).clip(upper=1.0)
        dia["scov"] = (dia["aln_length"] / dia["slen"]).clip(upper=1.0)

        dia["qcov"] = dia["qcov"].fillna(0)
        dia["scov"] = dia["scov"].fillna(0)

        dia = dia.sort_values(
            ["query_id", "bitscore", "pident", "qcov", "scov"],
            ascending=[True, False, False, False, False]
        )

        best = dia.groupby("query_id", as_index=False).first()

        best = best.rename(
            columns={
                "ref_id": "best_ref_id",
                "pident": "best_pident",
                "aln_length": "best_aln_length",
                "evalue": "best_evalue",
                "bitscore": "best_bitscore",
                "qcov": "best_qcov",
                "scov": "best_scov"
            }
        )

        best = best.merge(
            meta.rename(columns={"ref_id": "best_ref_id"}),
            on="best_ref_id",
            how="left"
        )

        best = best.rename(
            columns={
                "enzyme_family": "predicted_enzyme_family",
                "pathway_branch": "predicted_pathway_branch",
                "source": "best_ref_source",
                "source_confidence": "best_ref_source_confidence",
                "strict_status": "best_ref_strict_status",
                "label": "best_ref_label",
                "sequence_length": "best_ref_sequence_length",
                "original_header": "best_ref_original_header"
            }
        )

    else:
        best = pd.DataFrame(
            columns=[
                "query_id",
                "best_ref_id",
                "best_pident",
                "best_aln_length",
                "best_evalue",
                "best_bitscore",
                "best_qcov",
                "best_scov",
                "predicted_enzyme_family",
                "predicted_pathway_branch",
                "best_ref_source",
                "best_ref_label"
            ]
        )

    # --------------------------------------------------------
    # Merge prediction and family assignment
    # --------------------------------------------------------

    out = pred.merge(best, on="query_id", how="left")

    numeric_out_cols = [
        "best_pident",
        "best_qcov",
        "best_scov",
        "best_evalue",
        "best_bitscore",
        "best_aln_length"
    ]

    for c in numeric_out_cols:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")

    out["FlavoMine_candidate"] = (
        out["FlavoProtein_score"] >= args.threshold
    ).map({True: "yes", False: "no"})

    out["family_assignment_confidence"] = out.apply(
        assign_family_confidence,
        axis=1
    )

    fill_defaults = {
        "predicted_enzyme_family": "Unassigned",
        "predicted_pathway_branch": "Unassigned",
        "best_ref_id": "NA",
        "best_ref_source": "NA",
        "best_ref_label": "NA",
        "best_ref_source_confidence": "NA",
        "best_ref_strict_status": "NA",
        "best_ref_original_header": "NA"
    }

    for c, v in fill_defaults.items():
        if c in out.columns:
            out[c] = out[c].fillna(v)

    # --------------------------------------------------------
    # Reorder output columns
    # --------------------------------------------------------

    preferred_cols = [
        "query_id",
        "FlavoProtein_score",
        "FlavoMine_candidate",
        "FlavoMine_confidence_tier",
        "predicted_enzyme_family",
        "predicted_pathway_branch",
        "family_assignment_confidence",
        "best_ref_id",
        "best_ref_source",
        "best_ref_label",
        "best_pident",
        "best_qcov",
        "best_scov",
        "best_evalue",
        "best_bitscore",
        "best_aln_length"
    ]

    other_cols = [c for c in out.columns if c not in preferred_cols]
    out = out[preferred_cols + other_cols]

    out = out.sort_values(
        ["FlavoProtein_score", "best_bitscore"],
        ascending=[False, False]
    )

    # --------------------------------------------------------
    # Write outputs
    # --------------------------------------------------------

    out_all = os.path.join(args.outdir, "flavomine_family_assignment.tsv")

    out_high = os.path.join(
        args.outdir,
        "flavomine_family_assignment.high_confidence.tsv"
    )

    out_summary = os.path.join(
        args.outdir,
        "flavomine_family_summary.tsv"
    )

    out.to_csv(out_all, sep="\t", index=False)

    high = out[out["FlavoMine_candidate"] == "yes"].copy()
    high.to_csv(out_high, sep="\t", index=False)

    if high.shape[0] > 0:
        summary = (
            high.groupby(
                [
                    "predicted_enzyme_family",
                    "predicted_pathway_branch",
                    "family_assignment_confidence"
                ],
                dropna=False
            )
            .size()
            .reset_index(name="n_candidates")
            .sort_values("n_candidates", ascending=False)
        )
    else:
        summary = pd.DataFrame(
            columns=[
                "predicted_enzyme_family",
                "predicted_pathway_branch",
                "family_assignment_confidence",
                "n_candidates"
            ]
        )

    summary.to_csv(out_summary, sep="\t", index=False)

    print(f"[INFO] total proteins: {out.shape[0]}")
    print(f"[INFO] FlavoMine candidates score >= {args.threshold}: {high.shape[0]}")
    print(f"[SAVE] {diamond_out}")
    print(f"[SAVE] {out_all}")
    print(f"[SAVE] {out_high}")
    print(f"[SAVE] {out_summary}")
    print(f"[LOG]  {log_file}")


if __name__ == "__main__":
    main()
