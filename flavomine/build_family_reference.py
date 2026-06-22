#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import os
import subprocess
import pandas as pd


def read_fasta(path):
    seqs = {}
    order = []

    cur_id = None
    cur_header = None
    cur_seq = []

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue

            if line.startswith(">"):
                if cur_id is not None:
                    seqs[cur_id] = {
                        "header": cur_header,
                        "seq": "".join(cur_seq)
                    }
                    order.append(cur_id)

                cur_header = line[1:].strip()
                cur_id = cur_header.split()[0]
                cur_seq = []
            else:
                cur_seq.append(line.strip())

        if cur_id is not None:
            seqs[cur_id] = {
                "header": cur_header,
                "seq": "".join(cur_seq)
            }
            order.append(cur_id)

    return seqs, order


def write_fasta(records, out_faa):
    with open(out_faa, "w", encoding="utf-8") as out:
        for rid, rec in records.items():
            out.write(f">{rid}\n")
            seq = rec["seq"]
            for i in range(0, len(seq), 60):
                out.write(seq[i:i + 60] + "\n")


def run_cmd(cmd):
    print("[CMD]", " ".join(cmd))
    subprocess.run(cmd, check=True)


def main():
    parser = argparse.ArgumentParser(
        description="Build curated positive family reference for FlavoMine family assignment."
    )
    parser.add_argument("--train-fasta", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--make-diamond-db", action="store_true")
    parser.add_argument("--diamond", default="diamond")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    labels = pd.read_csv(args.labels, sep="\t", dtype=str)
    labels["label_binary"] = labels["label_binary"].astype(int)

    required = ["clean_id", "label_binary", "enzyme_family", "pathway_branch"]
    missing = [x for x in required if x not in labels.columns]
    if missing:
        raise RuntimeError(f"Missing required columns in labels: {missing}")

    pos = labels[labels["label_binary"] == 1].copy()

    seqs, _ = read_fasta(args.train_fasta)

    out_records = {}
    rows = []

    for _, r in pos.iterrows():
        cid = r["clean_id"]

        if cid not in seqs:
            continue

        family = r.get("enzyme_family", "")
        branch = r.get("pathway_branch", "")
        source = r.get("source", "")
        label = r.get("label", "")
        source_confidence = r.get("source_confidence", "")
        strict_status = r.get("strict_status", "")

        out_records[cid] = seqs[cid]

        rows.append({
            "ref_id": cid,
            "enzyme_family": family,
            "pathway_branch": branch,
            "source": source,
            "source_confidence": source_confidence,
            "strict_status": strict_status,
            "label": label,
            "sequence_length": len(seqs[cid]["seq"]),
            "original_header": seqs[cid]["header"]
        })

    out_faa = os.path.join(args.outdir, "flavomine_positive_family_reference.faa")
    out_meta = os.path.join(args.outdir, "flavomine_positive_family_reference.metadata.tsv")
    db_prefix = os.path.join(args.outdir, "flavomine_positive_family_reference")

    write_fasta(out_records, out_faa)
    pd.DataFrame(rows).to_csv(out_meta, sep="\t", index=False)

    print(f"[INFO] positive references written: {len(out_records)}")
    print(f"[SAVE] {out_faa}")
    print(f"[SAVE] {out_meta}")

    if args.make_diamond_db:
        run_cmd([
            args.diamond,
            "makedb",
            "--in", out_faa,
            "-d", db_prefix
        ])
        print(f"[SAVE] {db_prefix}.dmnd")


if __name__ == "__main__":
    main()
