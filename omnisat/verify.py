"""Verification and inference only (needs numpy + torch, nothing else, no downloads).

    python verify.py

1. Re-runs the committed weights on the committed test inputs and checks them against the committed predictions.
2. Recomputes CRPS for WeatherNext 3, the linear baseline and OMNI-Δ from those predictions.
"""
import os

import numpy as np
import torch

import model as M
from common import LEADS

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    d = np.load(f"{HERE}/results/test_inputs.npz")
    p = np.load(f"{HERE}/results/test_predictions.npz")
    D = M.Data.__new__(M.Data)
    for k in M.PACK + ("nb", "unseen", "region", "init", "split"):
        setattr(D, k, d[k])
    worst = 0.0
    for track, known in (("known", 1.0), ("unseen", 0.0)):
        ix = D.index("test", seen_only=known == 1.0, unseen_only=known == 0.0)
        q = 0
        for seed in M.SEEDS:
            net = M.Net(D.x.shape[-1], "full")
            net.load_state_dict(torch.load(f"{HERE}/weights/full_{seed}.pt"))
            q = q + M.predict(net, D, ix, known) / len(M.SEEDS)
        worst = max(worst, float(np.abs(q - p[f"{track}_full"]).max()))
        y = p[f"{track}_y"]
        for lead in LEADS:
            m = p[f"{track}_lead"] == lead
            print(f"{track:7s} +{lead:2d}h n={m.sum():5d}  CRPS  WN3 {M.crps(p[f'{track}_wn3'][m], y[m]).mean():.4f}"
                  f"  linear {M.crps(p[f'{track}_linear'][m], y[m]).mean():.4f}  OMNI {M.crps(q[m], y[m]).mean():.4f}")
    print("largest difference from committed predictions (deg C):", worst)
    assert worst < 1e-2, "inference does not reproduce the committed predictions"
    print("VERIFIED")


if __name__ == "__main__":
    main()
