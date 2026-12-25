"""Inference-only check of OMNI-3 (no training, no downloads):    python verify3.py

Loads the committed weights and test inputs, re-predicts the whole test period, and compares with the committed
predictions and scores.
"""
import json
import os
from types import SimpleNamespace

import lightgbm as lgb
import numpy as np
import torch

import model as M
import model3 as M3
from common import LEADS, QS

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    z = np.load(f"{HERE}/results/omni3_test_inputs.npz")
    p = np.load(f"{HERE}/results/omni3_predictions.npz")
    r = json.load(open(f"{HERE}/results/results3.json"))
    S0 = z["dk"].shape[0]
    G = SimpleNamespace(S0=S0, dk=z["dk"], **{k: z[k] for k in M3.GKEYS})
    Md = SimpleNamespace(S0=S0, static=z["static"], variant="full", **{k: z["m_" + k] for k in M3.MKEYS})
    ok = np.isfinite(G.y) & np.isfinite(G.wn).all(-1)
    models = [lgb.Booster(model_file=f"{HERE}/weights/omni3_gbm_{int(q * 100)}.txt") for q in QS]
    chosen, w = r["main_variant"], r["blend_weight_gbm"]
    worst = 0.0
    for track, known, sel in (("known", 1.0, ~z["unseen"]), ("unseen", 0.0, z["unseen"])):
        ix = np.stack(np.nonzero(ok & sel[None, :, None]), 1)
        net = 0
        for seed in M3.SEEDS:
            m = M3.make_net_from(G, Md, ix)
            m.load_state_dict(torch.load(f"{HERE}/weights/omni3_{chosen}_{seed}.pt"))
            net = net + M3.predict(m, G, Md, ix, known) / len(M3.SEEDS)
        blend = (1 - w) * net + w * M3.gbm_predict(models, G, Md, ix, known)
        out = np.sort(blend + np.array(r["conformal_shift"][track])[ix[:, 2]], 1).astype(np.float32)
        diff = float(np.abs(out - p[f"{track}_omni3"]).max())
        worst = max(worst, diff)
        y = G.y[ix[:, 0], ix[:, 1], ix[:, 2]]
        a, b = M.crps(out, y).mean(), M.crps(G.wn[ix[:, 0], ix[:, 1], ix[:, 2]], y).mean()
        print(f"{track:7s} n={len(y)}  OMNI-3 CRPS {a:.4f}  WeatherNext 3 CRPS {b:.4f}  ({100 * (a / b - 1):+.1f}%)"
              f"  max |re-inferred - committed| = {diff:.2e} K")
        assert abs(a - r["tracks"][track]["all"]["omni3"]["crps"]) < 2e-3
    print("VERIFIED" if worst < 0.05 else "MISMATCH")


if __name__ == "__main__":
    main()
