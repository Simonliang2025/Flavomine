#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import json
import joblib
import numpy as np
import pandas as pd

from flavomine.esm_embed import extract_embeddings
from flavomine.paths import default_protein_model


def confidence_tier(score):
    if score >= 0.98:
        return "Very_high"
    if score >= 0.95:
        return "High"
    if score >= 0.90:
        return "Medium"
    if score >= 0.20:
        return "Low"
    return "Unlikely"


def load_embedding(npz_file):
    data = np.load(npz_file, allow_pickle=True)
    ids = data["ids"].astype(str)
    X = data["embeddings"].astype(np.float32)

    headers = data["headers"].astype(str) if "headers" in data.files else ids
    lengths = data["sequence_length"].astype(int) if "sequence_length" in data.files else np.repeat(-1, len(ids))
    truncated = data["truncated"].astype(str) if "truncated" in data.files else np.repeat("unknown", len(ids))

    return ids, headers, X, lengths, truncated


def run_prediction(args):
    os.makedirs(args.outdir, exist_ok=True)

    embedding_file = os.path.join(args.outdir, "input.esm2_embedding.npz")
    model_file = args.model or str(default_protein_model())

    if not os.path.exists(model_file):
        raise RuntimeError(
            "FlavoMine protein model not found:\n"
            f"  {model_file}\n"
            "Install the bundled models, set FLAVOMINE_MODEL_DIR, or pass --model."
        )

    if args.embedding and os.path.exists(args.embedding):
        embedding_file = args.embedding
        print(f"[INFO] use existing embedding: {embedding_file}")
    elif os.path.exists(embedding_file):
        print(f"[INFO] reuse existing embedding: {embedding_file}")
    else:
        extract_embeddings(
            fasta=args.fasta,
            out_npz=embedding_file,
            model_key=args.esm_model,
            batch_size=args.batch_size,
            max_len=args.max_len,
            device=args.device,
            dtype="float32"
        )

    ids, headers, X, lengths, truncated = load_embedding(embedding_file)

    model = joblib.load(model_file)
    score = model.predict_proba(X)[:, 1]

    tiers = [confidence_tier(x) for x in score]
    df = pd.DataFrame({
        "query_id": ids,
        "protein_id": ids,
        "FlavoProtein_score": score,
        "FlavoMine_candidate": np.where(score >= args.threshold, "Yes", "No"),
        "FlavoMine_confidence_tier": tiers,
        "prediction": np.where(score >= args.threshold, "flavonoid_enzyme_candidate", "unlikely"),
        "confidence_tier": tiers,
        "sequence_length": lengths,
        "truncated": truncated,
        "original_header": headers
    })

    df = df.sort_values("FlavoProtein_score", ascending=False)

    out_all = os.path.join(args.outdir, "flavomine_protein_predictions.tsv")
    df.to_csv(out_all, sep="\t", index=False)

    high = df[df["confidence_tier"] == "High"].copy()
    medium = df[df["confidence_tier"].isin(["High", "Medium"])].copy()
    low = df[df["confidence_tier"].isin(["High", "Medium", "Low"])].copy()

    high.to_csv(
        os.path.join(args.outdir, "flavomine_protein_candidates.high_confidence.tsv"),
        sep="\t",
        index=False
    )

    medium.to_csv(
        os.path.join(args.outdir, "flavomine_protein_candidates.high_medium_confidence.tsv"),
        sep="\t",
        index=False
    )

    low.to_csv(
        os.path.join(args.outdir, "flavomine_protein_candidates.score_ge_0.20.tsv"),
        sep="\t",
        index=False
    )

    summary = {
        "input_fasta": args.fasta,
        "model_file": model_file,
        "n_proteins": int(df.shape[0]),
        "threshold_for_binary_prediction": args.threshold,
        "very_high_confidence_score_ge_0.98": int((df["confidence_tier"] == "Very_high").sum()),
        "high_confidence_score_0.95_0.98": int((df["confidence_tier"] == "High").sum()),
        "medium_confidence_score_0.90_0.95": int((df["confidence_tier"] == "Medium").sum()),
        "low_confidence_score_0.20_0.50": int((df["confidence_tier"] == "Low").sum()),
        "unlikely_score_lt_0.20": int((df["confidence_tier"] == "Unlikely").sum()),
        "output_all_predictions": out_all
    }

    with open(os.path.join(args.outdir, "flavomine_protein_summary.json"), "w", encoding="utf-8") as out:
        json.dump(summary, out, indent=2)

    print(json.dumps(summary, indent=2))


def main():
    parser = argparse.ArgumentParser(
        description="FlavoMine-Protein: identify strict flavonoid biosynthetic and modifying enzyme candidates."
    )

    parser.add_argument("--fasta", required=True, help="Input protein FASTA.")
    parser.add_argument("--outdir", required=True, help="Output directory.")
    parser.add_argument("--model", default=None, help="Trained FlavoMine protein model joblib.")
    parser.add_argument("--embedding", default="", help="Optional precomputed embedding npz.")
    parser.add_argument("--esm-model", default="esm2_t30_150M", choices=["esm2_t12_35M", "esm2_t30_150M"])
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--max-len", type=int, default=1022)
    parser.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
    parser.add_argument("--threshold", type=float, default=0.95)

    args = parser.parse_args()
    run_prediction(args)


if __name__ == "__main__":
    main()
