"""Train the increment forecaster, merge the members and evaluate.

    python3 research/scripts/train_weights.py          # ~ a few CPU minutes

Data are synthetic storms (no real observations).  Storms - not time windows -
are split into train / validation / test.  Writes
``research/artifacts/weights/*.npz`` and ``research/artifacts/evaluation.json``.
"""

from __future__ import annotations

import copy
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from nrc.config import GridConfig, get_config
from nrc.data.synthetic import SyntheticStorm
from nrc.model import neural as nn

WDIR = os.path.join(ROOT, "artifacts", "weights")
N_FRAMES, HIDDEN, SEEDS = 8, 96, range(5)
# (number of storms, random seed, parameter range)
SPLITS = {
    "train": (48, 100, "in"), "val": (8, 200, "in"),
    "test": (16, 300, "in"), "test_ood": (8, 400, "out"),
}


POINTS_PER_WINDOW = 1600
# training and validation storms cycle through these meshes
TRAIN_GRIDS = {
    "18x16x5": get_config("calibrate").grid,
    "32x32x8": get_config("verify").grid,
    "24x24x6": GridConfig(nr=24, ntheta=24, nz=6, r_max_km=224.0, azimuthal_truncation=8),
}
# never used in training
UNSEEN_GRID = GridConfig(nr=28, ntheta=20, nz=7, r_max_km=240.0, azimuthal_truncation=8)


def storms(n, seed, kind):
    rng = np.random.default_rng(seed)
    for i in range(n):
        if kind == "in":
            v, r, a = rng.uniform(.75, 1.25), rng.uniform(.75, 1.3), rng.uniform(.5, 1.5)
        else:  # outside the training range: stronger / larger or weaker / smaller
            hi = i % 2 == 0
            v = rng.uniform(1.3, 1.45) if hi else rng.uniform(.6, .7)
            r = rng.uniform(1.35, 1.55) if hi else rng.uniform(.6, .7)
            a = rng.uniform(1.6, 1.9)
        yield dict(seed=seed * 1000 + i, vmax_scale=v, rmw_scale=r,
                   phase=rng.uniform(0, 2 * np.pi), aerosol_scale=a)


def windows(split, grid=None):
    """Yields (grid, window) pairs; without ``grid`` storms cycle through TRAIN_GRIDS."""
    for n, kw in enumerate(storms(*SPLITS[split])):
        g = grid or list(TRAIN_GRIDS.values())[n % len(TRAIN_GRIDS)]
        cfg = copy.deepcopy(get_config("calibrate"))
        cfg.grid = g
        s = SyntheticStorm(cfg, **kw)
        for t in range(N_FRAMES - 1):
            yield g, s.window(t, n_frames=N_FRAMES)


def arrays(pairs):
    rng = np.random.default_rng(1)
    xs, ys = [], []
    for g, w in pairs:
        x, y = nn.features(w, g), nn.targets(w)
        j = rng.choice(len(x), min(POINTS_PER_WINDOW, len(x)), replace=False)
        xs.append(x[j])
        ys.append(y[j])
    return np.concatenate(xs), np.concatenate(ys)


def fit(weights, x, y, vx, vy, epochs, lr, seed, batch=1024, wd=1e-2):
    """AdamW with cosine decay; keeps the epoch with the lowest validation MSE."""
    rng = np.random.default_rng(seed)
    w = {k: v.copy() for k, v in weights.items()}
    m = {k: np.zeros_like(v) for k, v in w.items()}
    s = {k: np.zeros_like(v) for k, v in w.items()}
    steps, t, best = epochs * (len(x) // batch), 0, (np.inf, None)
    for _ in range(epochs):
        order = rng.permutation(len(x))
        for i in range(len(x) // batch):
            j = order[i * batch:(i + 1) * batch]
            _, g = nn.loss_and_grad(w, x[j], y[j])
            t += 1
            cur = lr * 0.5 * (1 + np.cos(np.pi * t / (steps + 1)))
            for k in w:
                m[k] = .9 * m[k] + .1 * g[k]
                s[k] = .99 * s[k] + .01 * g[k] ** 2
                step = (m[k] / (1 - .9 ** t)) / (np.sqrt(s[k] / (1 - .99 ** t)) + 1e-8)
                if k.startswith("W"):
                    step = step + wd * w[k]
                w[k] = (w[k] - cur * step).astype(np.float32)
        val = float(np.mean((nn.mlp(w, vx)[0] - vy) ** 2))
        if val < best[0]:
            best = (val, {k: v.copy() for k, v in w.items()})
    return best[1], best[0]


def rmse_table(ws, predictors):
    """RMSE per variable for each predictor (name -> window -> dict)."""
    count = 0
    acc = {n: {k: 0.0 for k in nn.OUTPUTS} for n in predictors}
    for w in ws:
        count += 1
        for name, fn in predictors.items():
            pred = fn(w)
            for k in nn.OUTPUTS:
                acc[name][k] += float(np.mean((pred[k] - w["next"][k]) ** 2))
    return {n: {k: (v / count) ** .5 for k, v in d.items()} for n, d in acc.items()}


def skill(table, name):
    """Mean over variables of 1 - RMSE / RMSE(persistence)."""
    return float(np.mean([1 - table[name][k] / table["persistence"][k] for k in nn.OUTPUTS]))


def main():
    t0 = time.time()
    os.makedirs(WDIR, exist_ok=True)
    x, y = arrays(windows("train"))
    vx, vy = arrays(windows("val"))
    mean, std = x.mean(0), x.std(0)
    std = np.where(std < 1e-6, 1.0, std).astype(np.float32)
    ystd = y.std(0) + 1e-12
    x, vx = (x - mean) / std, (vx - mean) / std
    y, vy = y / ystd, vy / ystd
    norm = dict(x_mean=mean, x_std=std, y_std=ystd)
    print(f"train points {len(x)}, inputs {x.shape[1]}, data built in {time.time()-t0:.0f}s", flush=True)

    shared, val = fit(nn.init_weights(x.shape[1], HIDDEN, 0), x, y, vx, vy, 10, 4e-3, 0)
    print(f"shared pretrain val mse {val:.4f}", flush=True)
    members, vals = [], []
    for seed in SEEDS:
        w, val = fit(shared, x, y, vx, vy, 30, 3e-3, seed + 1)
        ck = {**w, **norm}
        nn.save_checkpoint(os.path.join(WDIR, f"member_{seed}.npz"), ck)
        members.append(ck)
        vals.append(val)
        print(f"member {seed} val mse {val:.4f}  ({time.time()-t0:.0f}s)", flush=True)

    merged = nn.merge_weights(members)
    nn.save_checkpoint(os.path.join(WDIR, "nrc_merged.npz"), merged)
    merged_val = float(np.mean((nn.mlp(merged, vx)[0] - vy) ** 2))
    print(f"merged val mse {merged_val:.4f}")

    # ridge regression on the same inputs; strength chosen on validation
    ata = np.zeros((x.shape[1] + 1,) * 2)
    aty = np.zeros((x.shape[1] + 1, y.shape[1]))
    for k in range(0, len(x), 50000):
        a = np.concatenate([x[k:k + 50000], np.ones((len(x[k:k + 50000]), 1))], 1)
        ata += a.T @ a
        aty += a.T @ y[k:k + 50000]
    av = np.concatenate([vx, np.ones((len(vx), 1))], 1)
    sols = [np.linalg.solve(ata + lam * np.eye(len(ata)), aty) for lam in (1e-1, 1e1, 1e3, 1e5)]
    beta = min(sols, key=lambda b: np.mean((av @ b - vy) ** 2))

    def with_base(w, inc):
        base = nn.base_fields(w)
        return {k: base[k] + inc[:, i].reshape(base["u"].shape) for i, k in enumerate(nn.OUTPUTS)}

    def ridge(w, grid):
        xn = (nn.features(w, grid) - mean) / std
        return with_base(w, (np.concatenate([xn, np.ones((len(xn), 1))], 1) @ beta) * ystd)

    def predictors(grid):
        return {
        # persistence and extrapolation are given the true state at t
        "persistence": lambda w: {k: w["current"][k] for k in nn.OUTPUTS},
        "linear_extrapolation": lambda w: {k: 2 * w["current"][k] - w["movie"][-2][k] for k in nn.OUTPUTS},
        "ridge": lambda w: ridge(w, grid),
        "member_0": lambda w: nn.predict_fields(members[0], w, grid),
        "ensemble_mean": lambda w: {
            k: np.mean([p[k] for p in ps], axis=0)
            for ps in [[nn.predict_fields(m, w, grid) for m in members]] for k in nn.OUTPUTS},
        "merged_weights": lambda w: nn.predict_fields(merged, w, grid),
    }
    report = {"data": "synthetic storms only; no real observations",
              "n_params": int(sum(v.size for k, v in merged.items() if k[0] in "Wb")),
              "n_members": len(members), "member_val_mse": vals, "merged_val_mse": merged_val,
              "train_grids": list(TRAIN_GRIDS),
              "splits": {k: v[0] for k, v in SPLITS.items()}, "results": {}}
    grids = {**TRAIN_GRIDS, "unseen_28x20x7": UNSEEN_GRID}
    for split in ("test", "test_ood"):
        for gname, grid in grids.items():
            ws = (w for _, w in windows(split, grid))
            preds = predictors(grid)
            table = rmse_table(ws, preds)
            key = f"{split}@{gname}"
            report["results"][key] = {
                "rmse": table, "skill_vs_persistence": {n: skill(table, n) for n in preds}}
            print(key, {n: round(skill(table, n), 3) for n in preds}, flush=True)
    with open(os.path.join(ROOT, "artifacts", "evaluation.json"), "w") as f:
        json.dump(report, f, indent=1)
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
