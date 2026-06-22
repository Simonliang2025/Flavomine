#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import re
import argparse
import numpy as np
import torch
import esm


MODEL_ZOO = {
    "esm2_t12_35M": "esm2_t12_35M_UR50D",
    "esm2_t30_150M": "esm2_t30_150M_UR50D",
}


def read_fasta(path):
    records = []
    header = None
    seqs = []

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n").rstrip("\r")
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    pid = header[1:].split()[0]
                    records.append((pid, header[1:], "".join(seqs)))
                header = line
                seqs = []
            else:
                seqs.append(line.strip())

    if header is not None:
        pid = header[1:].split()[0]
        records.append((pid, header[1:], "".join(seqs)))

    return records


def clean_sequence(seq):
    seq = seq.upper()
    seq = re.sub(r"[^ACDEFGHIKLMNPQRSTVWYBXZUO.-]", "X", seq)
    seq = seq.replace(".", "").replace("-", "")
    return seq


def load_model(model_key, device):
    model_name = MODEL_ZOO.get(model_key, model_key)

    if model_name == "esm2_t12_35M_UR50D":
        model, alphabet = esm.pretrained.esm2_t12_35M_UR50D()
        layer = 12
    elif model_name == "esm2_t30_150M_UR50D":
        model, alphabet = esm.pretrained.esm2_t30_150M_UR50D()
        layer = 30
    else:
        raise ValueError(f"Unsupported ESM2 model: {model_key}")

    model = model.eval().to(device)
    return model, alphabet, layer, model_name


def batch_iter(records, batch_size):
    for i in range(0, len(records), batch_size):
        yield records[i:i + batch_size]


def extract_embeddings(
    fasta,
    out_npz,
    model_key="esm2_t30_150M",
    batch_size=1,
    max_len=1022,
    device="auto",
    dtype="float32"
):
    if device == "auto":
        device_use = "cuda" if torch.cuda.is_available() else "cpu"
    else:
        device_use = device

    os.makedirs(os.path.dirname(out_npz), exist_ok=True)

    raw_records = read_fasta(fasta)

    records = []
    for pid, full_header, seq in raw_records:
        clean_seq = clean_sequence(seq)
        original_len = len(clean_seq)
        truncated = "no"

        if len(clean_seq) > max_len:
            clean_seq = clean_seq[:max_len]
            truncated = "yes"

        if len(clean_seq) == 0:
            continue

        records.append((pid, full_header, clean_seq, original_len, truncated))

    print(f"[INFO] input records: {len(raw_records)}")
    print(f"[INFO] valid records: {len(records)}")
    print(f"[INFO] device: {device_use}")
    print(f"[INFO] model: {model_key}")

    model, alphabet, layer, model_name = load_model(model_key, device_use)
    batch_converter = alphabet.get_batch_converter()

    ids = []
    headers = []
    embeddings = []
    lengths = []
    truncated_flags = []

    with torch.no_grad():
        for bidx, batch in enumerate(batch_iter(records, batch_size), 1):
            labels = [x[0] for x in batch]
            full_headers = [x[1] for x in batch]
            seqs = [x[2] for x in batch]
            original_lengths = [x[3] for x in batch]
            truncs = [x[4] for x in batch]

            batch_data = list(zip(labels, seqs))
            _, _, batch_tokens = batch_converter(batch_data)
            batch_tokens = batch_tokens.to(device_use)

            results = model(
                batch_tokens,
                repr_layers=[layer],
                return_contacts=False
            )

            reps = results["representations"][layer]

            for i, seq in enumerate(seqs):
                seq_len = len(seq)
                emb = reps[i, 1:seq_len + 1].mean(0).detach().cpu().numpy()

                if dtype == "float16":
                    emb = emb.astype(np.float16)
                else:
                    emb = emb.astype(np.float32)

                ids.append(labels[i])
                headers.append(full_headers[i])
                embeddings.append(emb)
                lengths.append(original_lengths[i])
                truncated_flags.append(truncs[i])

            if bidx % 10 == 0:
                print(f"[INFO] processed batches: {bidx}", flush=True)

    X = np.vstack(embeddings)

    np.savez_compressed(
        out_npz,
        ids=np.array(ids, dtype=object),
        headers=np.array(headers, dtype=object),
        embeddings=X,
        sequence_length=np.array(lengths, dtype=np.int32),
        truncated=np.array(truncated_flags, dtype=object),
        model=np.array([model_name], dtype=object),
        repr_layer=np.array([layer], dtype=np.int32),
    )

    ids_out = out_npz.replace(".npz", ".ids.tsv")
    with open(ids_out, "w", encoding="utf-8") as out:
        out.write("protein_id\tsequence_length\ttruncated\tmodel\trepr_layer\toriginal_header\n")
        for pid, length, trunc, header in zip(ids, lengths, truncated_flags, headers):
            out.write(f"{pid}\t{length}\t{trunc}\t{model_name}\t{layer}\t{header}\n")

    print(f"[INFO] saved embedding: {out_npz}")
    print(f"[INFO] shape: {X.shape}")
    print(f"[INFO] saved ids: {ids_out}")

    return out_npz


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--model", default="esm2_t30_150M")
    parser.add_argument("--batch-size", type=int, default=1)
    parser.add_argument("--max-len", type=int, default=1022)
    parser.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
    parser.add_argument("--dtype", default="float32", choices=["float32", "float16"])
    args = parser.parse_args()

    extract_embeddings(
        fasta=args.fasta,
        out_npz=args.out,
        model_key=args.model,
        batch_size=args.batch_size,
        max_len=args.max_len,
        device=args.device,
        dtype=args.dtype
    )


if __name__ == "__main__":
    main()
