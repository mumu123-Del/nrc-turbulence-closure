"""Validation and inference only: rebuild OMNI-Δ2 test predictions from committed weights and inputs.

    python verify_v2.py      (no downloads; needs numpy, torch, lightgbm)
"""
import json
import os

import lightgbm as lgb
import numpy as np
import torch

import model as M
import model2 as M2
from common import LEADS, QS

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    d = np.load(f"{HERE}/results/test_inputs.npz")
    p = np.load(f"{HERE}/results/v2_predictions.npz")
    res = json.load(open(f"{HERE}/results/results_v2.json"))
    D = M.Data.__new__(M.Data)
    for k in M.PACK + ("nb", "unseen", "region", "init", "split"):
        setattr(D, k, d[k])
    D.x = np.concatenate([D.x, np.load(f"{HERE}/results/v2_extra_inputs.npz")["extra"]], -1)
    nets = []
    for seed in M.SEEDS:
        net = M.Net(D.x.shape[-1], "v2net")
        net.load_state_dict(torch.load(f"{HERE}/weights/v2net_{seed}.pt"))
        nets.append(net)
    trees = [lgb.Booster(model_file=f"{HERE}/weights/gbm_{int(q * 100)}.txt") for q in QS]
    w = res["blend_weight_gbm"]
    worst = 0.0
    for t, flag in (("known", 1.0), ("unseen", 0.0)):
        ix = M2.test_ix(D, t)
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        net = sum(M.predict(n, D, ix, flag) for n in nets) / len(nets)
        X = M2.table(D, ix, np.full(len(ix), flag))
        tree = np.sort(np.stack([m.predict(X) for m in trees], 1) + D.wn[i, s, l, 2:3], 1)
        q = np.sort((1 - w) * net + w * tree + np.array(res["conformal_shift"][t], np.float32)[l], 1)
        worst = max(worst, float(np.abs(q - p[f"{t}_v2"]).max()))
        y = D.y[i, s, l]
        print(t, "n", len(y), "CRPS wn3 %.4f  omni-v2 %.4f" % (M.crps(D.wn[i, s, l], y).mean(), M.crps(q, y).mean()))
        for k, lead in enumerate(LEADS):
            print("   %2dh wn3 %.4f  v2 %.4f" % (lead, M.crps(D.wn[i, s, l], y)[l == k].mean(), M.crps(q, y)[l == k].mean()))
    print("largest difference from committed predictions (°C): %.5f" % worst)
    assert worst < 0.01


if __name__ == "__main__":
    main()
