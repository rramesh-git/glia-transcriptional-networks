"""Train the multi-task TF-binding CNN on ENCODE ChIP-seq peaks (hg38) and
export it to ONNX for in-browser inference.

Data: 90 TFs, one ENCODE IDR/pooled narrowPeak set each. Positives are
summit-centered 500bp windows (up to PER_TF peaks per task); negatives are
random 500bp windows from canonical chromosomes. Labels are multi-task
BCE (a peak of TF t sets task t; other tasks implicit 0).

Model: 3x Conv1d -> global max pool -> dense -> per-TF sigmoid heads.
Runtime: CPU; ~2 epochs.

Outputs (to app/ for deployment as static assets):
  app/tf_cnn.onnx        the exported model
  app/tf_cnn_meta.json   task names + input shape + disclosure text
"""
import gzip
import json
import os
import random
import struct
import sys

import numpy as np
import torch
import torch.nn as nn

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ENCODE_DIR = os.path.join(ROOT, "data", "raw", "encode_tf")
FASTA = os.path.join(ROOT, "data", "raw", "genome", "hg38.fa.gz")
SEQ_LEN = 500
PER_TF = 4000
N_NEG = 40000
EPOCHS = 2
BATCH = 256
LR = 1e-3
SEED = 20261227

random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)


# ---------- load canonical chromosome sequences ----------

def load_chroms():
    chroms = {}
    want = {f"{i}" for i in range(1, 23)} | {"X", "Y"}
    name = None
    buf = []
    with gzip.open(FASTA, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if name in want:
                    chroms[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name in want:
        chroms[name] = "".join(buf).upper()
    return chroms


CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


def one_hot(seq):
    arr = np.zeros((4, len(seq)), dtype=np.float32)
    for i, ch in enumerate(seq):
        c = CODE.get(ch)
        if c is not None:
            arr[c, i] = 1.0
    return arr


def main():
    manifest = json.load(open(os.path.join(ENCODE_DIR, "manifest.json")))
    tfs = sorted(manifest)
    print(f"{len(tfs)} tasks")
    chroms = load_chroms()
    print(f"chromosomes loaded: {sorted(chroms)}")

    # positives: summit-centered windows
    pos = {tf: [] for tf in tfs}
    for tf in tfs:
        f = os.path.join(ENCODE_DIR, manifest[tf]["file"])
        rows = []
        with gzip.open(f, "rt") as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 10:
                    continue
                chrom = p[0][3:] if p[0].startswith("chr") else p[0]
                try:
                    summit = int(p[9]) if p[9] not in (".", "-1", "") else (int(p[2]) - int(p[1])) // 2
                except ValueError:
                    summit = (int(p[2]) - int(p[1])) // 2
                rows.append((chrom, int(p[1]), summit))
        random.shuffle(rows)
        for chrom, start, summit in rows[:PER_TF]:
            if chrom not in chroms:
                continue
            c = start + summit  # summit absolute position
            if c < SEQ_LEN // 2 or c + SEQ_LEN // 2 > len(chroms[chrom]):
                continue
            pos[tf].append((chrom, c))
        print(f"  {tf}: {len(pos[tf])} usable peaks")

    # unique sequences + task labels
    seq_map = {}
    labels = {}
    for ti, tf in enumerate(tfs):
        for chrom, c in pos[tf]:
            key = (chrom, c)
            if key not in seq_map:
                seq_map[key] = None
            labels.setdefault(key, np.zeros(len(tfs), dtype=np.float32))[ti] = 1.0

    # negatives
    chrom_names = sorted(chroms)
    target_total = sum(len(v) for v in pos.values()) + N_NEG
    while len(seq_map) < target_total:
        chrom = random.choice(chrom_names)
        L = len(chroms[chrom])
        c = random.randint(SEQ_LEN // 2, L - SEQ_LEN // 2)
        if (chrom, c) not in seq_map:
            seq_map[(chrom, c)] = None
            if (chrom, c) not in labels:
                labels[(chrom, c)] = np.zeros(len(tfs), dtype=np.float32)

    keys = list(seq_map)
    print(f"{len(keys)} sequences total")

    X = np.zeros((len(keys), 4, SEQ_LEN), dtype=np.float32)
    Y = np.zeros((len(keys), len(tfs)), dtype=np.float32)
    for i, k in enumerate(keys):
        chrom, c = k
        seq = chroms[chrom][c - SEQ_LEN // 2:c + SEQ_LEN // 2]
        X[i] = one_hot(seq)
        Y[i] = labels.get(k, np.zeros(len(tfs), dtype=np.float32))

    # split
    idx = np.arange(len(keys))
    np.random.shuffle(idx)
    n_val = max(10000, len(keys) // 10)
    val_idx, tr_idx = idx[:n_val], idx[n_val:]
    Xtr, Ytr = X[tr_idx], Y[tr_idx]
    Xv, Yv = X[val_idx], Y[val_idx]
    print(f"train {len(tr_idx)} / val {len(val_idx)}")

    # class weights: positives are rare per task
    pos_rate = Ytr.mean(axis=0)
    pos_weight = torch.tensor(np.clip((1.0 - pos_rate) / np.maximum(pos_rate, 1e-4), 1.0, 50.0), dtype=torch.float32)

    class Net(nn.Module):
        def __init__(self, n_tasks):
            super().__init__()
            self.body = nn.Sequential(
                nn.Conv1d(4, 64, 15, padding=7), nn.ReLU(),
                nn.Conv1d(64, 64, 15, padding=7), nn.ReLU(),
                nn.Conv1d(64, 96, 9, padding=4), nn.ReLU(),
            )
            self.head = nn.Sequential(
                nn.Linear(96, 256), nn.ReLU(), nn.Dropout(0.3),
                nn.Linear(256, n_tasks),
            )

        def forward(self, x):
            h = self.body(x)
            pooled = h.max(dim=2).values
            return self.head(pooled)

    net = Net(len(tfs))
    opt = torch.optim.Adam(net.parameters(), lr=LR)
    lossf = nn.BCEWithLogitsLoss(pos_weight=pos_weight)

    def batches(Xa, Ya, bs):
        for i in range(0, len(Xa), bs):
            yield torch.from_numpy(Xa[i:i + bs]), torch.from_numpy(Ya[i:i + bs])

    for ep in range(EPOCHS):
        net.train()
        tot = 0.0
        nb = 0
        order = np.arange(len(Xtr))
        np.random.shuffle(order)
        Xs, Ys = Xtr[order], Ytr[order]
        for xb, yb in batches(Xs, Ys, BATCH):
            opt.zero_grad()
            out = net(xb)
            loss = lossf(out, yb)
            loss.backward()
            opt.step()
            tot += loss.item()
            nb += 1
            if nb % 50 == 0:
                print(f"  epoch {ep + 1} batch {nb} loss {tot / nb:.4f}", flush=True)
        # validation AUC per task (approximate: mean of top predictions)
        net.eval()
        with torch.no_grad():
            scores = []
            truths = []
            for i in range(0, len(Xv), 1024):
                out = net(torch.from_numpy(Xv[i:i + 1024]))
                scores.append(torch.sigmoid(out).numpy())
            S = np.vstack(scores)
        for ti in range(len(tfs)):
            m = Yv[:, ti] > 0
            if m.sum() and (~m).sum():
                # quick AUC via rank statistic
                ranks = S[:, ti].argsort().argsort() + 1
                r_pos = ranks[m].sum()
                auc = (r_pos - m.sum() * (m.sum() + 1) / 2) / (m.sum() * (~m).sum())
                print(f"  task {tfs[ti]}: val AUC {auc:.3f} (n_pos {int(m.sum())})")

    # export ONNX (with sigmoid applied so consumers get probabilities)
    class ProbNet(nn.Module):
        def __init__(self, net):
            super().__init__()
            self.net = net

        def forward(self, x):
            return torch.sigmoid(self.net(x))

    pnet = ProbNet(net).eval()
    dummy = torch.zeros(1, 4, SEQ_LEN)
    out_onnx = os.path.join(ROOT, "app", "tf_cnn.onnx")
    torch.onnx.export(
        pnet, dummy, out_onnx,
        input_names=["sequence"], output_names=["tf_scores"],
        dynamic_axes={"sequence": {0: "batch"}, "tf_scores": {0: "batch"}},
        opset_version=13,
    )
    meta = {
        "tasks": tfs,
        "seq_len": SEQ_LEN,
        "model": "3x Conv1d (64/64/96, k 15/15/9) -> global max pool -> dense 256 -> per-TF sigmoid",
        "training_data": "ENCODE TF ChIP-seq IDR/pooled narrowPeaks, hg38, one experiment per TF, summit-centered 500bp positives, random genomic negatives",
        "disclosure": "sequence-level binding propensity only; cell-type context (chromatin, cofactors) is not modeled; trained on human data, applied to rat sequence as motif-level approximation",
    }
    with open(os.path.join(ROOT, "app", "tf_cnn_meta.json"), "w", encoding="utf-8") as fh:
        json.dump(meta, fh, indent=1)
    print(f"exported {out_onnx} ({os.path.getsize(out_onnx)} bytes)")


if __name__ == "__main__":
    main()
