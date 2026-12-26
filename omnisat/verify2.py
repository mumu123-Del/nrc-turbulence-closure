"""Inference-only check of OMNI-2 from committed weights and test inputs (numpy + torch, no downloads).

    python verify2.py
"""
import json
import os

import numpy as np
import torch

import model as M
import model2 as M2

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    d = np.load(f"{HERE}/results/test_inputs.npz")
    D = M.Data.__new__(M.Data)
    for k in M.PACK + ("nb", "unseen", "region", "init", "split"):
        setattr(D, k, d[k])
    res = json.load(open(f"{HERE}/results/results2.json"))
    p = np.load(f"{HERE}/results/test_predictions2.npz")
    G = M2.neighbours(D)
    worst = 0.0
    for track, known in (("known", 1.0), ("unseen", 0.0)):
        ix = D.index("test", seen_only=known == 1.0, unseen_only=known == 0.0)
        g = 0
        for seed in M.SEEDS:
            net = M2.GraphNet(D.x.shape[-1])
            net.load_state_dict(torch.load(f"{HERE}/weights/{res['selected']}_{seed}.pt"))
            g = g + M2.predict(net, D, G, ix, known) / len(M.SEEDS)
        blend = (M2.v1_predict(D, ix, known) + g) / 2
        q = M2.adapt(D, G[0], ix, blend, known == 1.0, *res["correction"])
        worst = max(worst, float(np.abs(q - p[f"{track}_omni2"]).max()))
        y = p[f"{track}_y"]
        print(f"{track:7s} n={len(y)}  CRPS  WN3 {M.crps(p[f'{track}_wn3'], y).mean():.4f}  OMNI-2 {M.crps(q, y).mean():.4f}")
    print("largest difference from committed predictions (deg C):", worst)
    assert worst < 1e-2, "inference does not reproduce the committed predictions"
    print("VERIFIED")


if __name__ == "__main__":
    main()
