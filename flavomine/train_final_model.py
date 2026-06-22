#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import json
import joblib
import numpy as np
import pandas as pd

from lightgbm import LGBMClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import (
    roc_auc_score,
    average_precision_score,
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    matthews_corrcoef,
    confusion_matrix,
)


def load_embedding(npz_file):
    data = np.load(npz_file, allow_pickle=True)
    ids = data["ids"].astype(str)
    X = data["embeddings"].astype(np.float32)
    return ids, X


def main():
    parser = argparse.ArgumentParser(
        description="Train final FlavoMine-Protein strict enzyme model."
    )
    parser.add_argument("--embedding", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--n-jobs", type=int, default=8)
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    ids, X = load_embedding(args.embedding)

    labels = pd.read_csv(args.labels, sep="\t", dtype=str)
    labels["label_binary"] = labels["label_binary"].astype(int)

    emb_df = pd.DataFrame({
        "clean_id": ids,
        "row_index": np.arange(len(ids))
    })

    df = emb_df.merge(labels, on="clean_id", how="inner")

    if df.shape[0] != labels.shape[0]:
        missing = set(labels["clean_id"]) - set(df["clean_id"])
        raise RuntimeError(f"Some label IDs missing from embedding: {len(missing)}")

    X = X[df["row_index"].values]
    y = df["label_binary"].values

    model = LGBMClassifier(
        objective="binary",
        n_estimators=1200,
        learning_rate=0.02,
        num_leaves=63,
        max_depth=-1,
        subsample=0.85,
        colsample_bytree=0.85,
        reg_alpha=0.2,
        reg_lambda=1.0,
        class_weight="balanced",
        random_state=args.seed,
        n_jobs=args.n_jobs,
        verbosity=-1,
    )

    # Internal CV only for final model sanity check.
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=args.seed)
    prob_cv = cross_val_predict(
        model,
        X,
        y,
        cv=cv,
        method="predict_proba",
        n_jobs=1
    )[:, 1]

    pred_cv = (prob_cv >= 0.5).astype(int)

    cv_metrics = {
        "n_total": int(len(y)),
        "positive": int(y.sum()),
        "negative": int((y == 0).sum()),
        "AUROC": float(roc_auc_score(y, prob_cv)),
        "AUPRC": float(average_precision_score(y, prob_cv)),
        "accuracy": float(accuracy_score(y, pred_cv)),
        "precision": float(precision_score(y, pred_cv, zero_division=0)),
        "recall": float(recall_score(y, pred_cv, zero_division=0)),
        "F1": float(f1_score(y, pred_cv, zero_division=0)),
        "MCC": float(matthews_corrcoef(y, pred_cv)),
        "confusion_matrix": confusion_matrix(y, pred_cv).tolist(),
    }

    # Fit final model on all strict data.
    model.fit(X, y)

    model_file = os.path.join(args.outdir, "flavomine_protein_lgbm.strict_v1.joblib")
    joblib.dump(model, model_file)

    meta = {
        "model_name": "FlavoMine-Protein strict enzyme classifier v1",
        "model_file": os.path.basename(model_file),
        "embedding_model": "esm2_t30_150M_UR50D",
        "embedding_layer": 30,
        "embedding_pooling": "mean",
        "task": "strict flavonoid biosynthetic and modifying enzyme prediction",
        "positive_definition": "strict flavonoid biosynthetic and modifying enzymes",
        "excluded_positive_types": [
            "transcription factors",
            "transporters",
            "signaling proteins",
            "broad regulators",
            "auxiliary flavonoid-associated proteins"
        ],
        "score_interpretation": {
            "high_confidence": "score >= 0.90",
            "medium_confidence": "0.50 <= score < 0.90",
            "low_confidence": "0.20 <= score < 0.50",
            "unlikely": "score < 0.20"
        },
        "training_samples": {
            "total": int(len(y)),
            "positive": int(y.sum()),
            "negative": int((y == 0).sum())
        },
        "internal_cv_metrics": cv_metrics
    }

    with open(os.path.join(args.outdir, "flavomine_protein_lgbm.strict_v1.meta.json"), "w", encoding="utf-8") as out:
        json.dump(meta, out, indent=2)

    df_out = df.copy()
    df_out["cv_prob_positive"] = prob_cv
    df_out.to_csv(
        os.path.join(args.outdir, "flavomine_protein_final_training_cv_predictions.tsv"),
        sep="\t",
        index=False
    )

    print(json.dumps(meta, indent=2))


if __name__ == "__main__":
    main()
