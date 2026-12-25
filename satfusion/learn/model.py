"""Geometry-supervised cloud-height network.

    python -m learn.model patches
    python -m learn.model train NAME SEED      NAME in {M, M1, PIX}
"""
import glob
import os
import sys
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

OUT = os.environ.get("SF_DATA", "/tmp/sfdata")
HERE = os.path.dirname(__file__)
B13 = 3
P = 48
QS = torch.tensor([0.1, 0.5, 0.9]).view(1, 3, 1, 1)


def load(path):
    return dict(np.load(path))


def features(s, rows=slice(None), cols=slice(None)):
    bt = s["x"][:, rows, cols].astype(np.float32) / 100
    bt = np.where(bt > 100, bt, 290.0)
    b13 = bt[B13]
    # window brightness temperature plus band differences, which carry the thin-cirrus information
    ch = [(b13 - 260) / 30] + [(bt[i] - b13) / 10 for i in (0, 1, 2, 4, 5)]
    ch += [s["cz"][rows, cols].astype(np.float32), s["lat"][rows, cols].astype(np.float32) / 45]
    return np.stack(ch).astype(np.float32)


class Block(nn.Module):
    def __init__(self, c, d, k):
        super().__init__()
        self.a = nn.Conv2d(c, c, k, padding=d * (k // 2), dilation=d)
        self.b = nn.Conv2d(c, c, 1)

    def forward(self, x):
        return x + self.b(F.gelu(self.a(x)))


class Net(nn.Module):
    def __init__(self, name, c=32):
        super().__init__()
        self.name = name
        self.cin = [0, 6, 7] if name == "M1" else list(range(8))
        k = 1 if name == "PIX" else 3
        self.stem = nn.Conv2d(len(self.cin), c, 1)
        self.blocks = nn.Sequential(*[Block(c, d, k) for d in (1, 2, 4, 8, 1)])
        self.head = nn.Conv2d(c, 4, 1)

    def forward(self, x):
        o = self.head(F.gelu(self.blocks(self.stem(x[:, self.cin]))))
        mid = 6 + 5 * o[:, 0]
        q = torch.stack([mid - 3 * F.softplus(o[:, 1] - 1), mid, mid + 3 * F.softplus(o[:, 2] - 1)], 1)
        return q, o[:, 3]


def patches(split, per_scene):
    rng = np.random.default_rng(0)
    X, H, C = [], [], []
    for p in sorted(glob.glob(f"{OUT}/{split}/*.npz")):
        s = load(p)
        H0, W0 = s["h"].shape
        got = 0
        for _ in range(per_scene * 6):
            r, c = rng.integers(0, H0 - P), rng.integers(0, W0 - P)
            sl = (slice(r, r + P), slice(c, c + P))
            if np.isfinite(s["h"][sl]).mean() < 0.05 and rng.random() < 0.9:
                continue
            X.append(features(s, *sl).astype(np.float16))
            H.append(s["h"][sl])
            C.append(s["cm"][sl])
            got += 1
            if got == per_scene:
                break
    for n, a in (("X", X), ("H", H), ("C", C)):
        np.save(f"{OUT}/{split}_{n}.npy", np.stack(a))
    print(split, len(X), "patches")


def loss_fn(q, logit, h, cm):
    m = torch.isfinite(h)
    e = torch.where(m, h, 0.0).unsqueeze(1) - q
    pin = torch.maximum(QS * e, (QS - 1) * e)
    pin = (pin * m.unsqueeze(1)).sum() / (m.sum() * 3 + 1)
    w = (cm >= 0).float()
    bce = (F.binary_cross_entropy_with_logits(logit, cm.clamp(0).float(), reduction="none") * w).sum() / (w.sum() + 1)
    return pin + 0.3 * bce, pin


def train(name, seed, steps):
    torch.set_num_threads(1)
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    X, H, C = (np.load(f"{OUT}/train_{n}.npy", mmap_mode="r") for n in "XHC")
    vX, vH, vC = (torch.from_numpy(np.load(f"{OUT}/val_{n}.npy")) for n in "XHC")
    net = Net(name)
    opt = torch.optim.AdamW(net.parameters(), lr=4e-3, weight_decay=0.02)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 4e-3, total_steps=steps, pct_start=0.1)
    best, t0 = 1e9, time.time()
    for it in range(1, steps + 1):
        i = np.sort(rng.integers(0, len(X), 12))
        x, h, c = (torch.from_numpy(np.array(a[i])) for a in (X, H, C))
        x, h = x.float(), h.float()
        for dim in (-1, -2):
            if rng.random() < 0.5:
                x, h, c = x.flip(dim), h.flip(dim), c.flip(dim)
        loss, _ = loss_fn(*net(x), h, c)
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(net.parameters(), 5)
        opt.step()
        sch.step()
        if it % 250 == 0 or it == steps:
            with torch.no_grad():
                v = np.mean([loss_fn(*net(vX[j:j + 32].float()), vH[j:j + 32].float(), vC[j:j + 32])[1].item()
                             for j in range(0, len(vX), 32)])
            print(f"{name}{seed} it {it} train {loss.item():.4f} val_pinball {v:.4f} {time.time()-t0:.0f}s", flush=True)
            if v < best:
                best = v
                torch.save(net.state_dict(), f"{HERE}/weights/{name}_{seed}.pt")


if __name__ == "__main__":
    os.makedirs(f"{HERE}/weights", exist_ok=True)
    if sys.argv[1] == "patches":
        patches("train", 350)
        patches("val", 150)
    else:
        train(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 3000)
