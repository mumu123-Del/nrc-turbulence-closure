"""H7 (preregistered): do 16 ABI bands tell rain / drop-size parameters at the disdrometers better than 10.3 um alone?

    python dsd_model.py        train 2024, test Jan-Mar 2025
"""
import json
import os

import numpy as np
import torch
import torch.nn as nn

from common import DATA

HERE = os.path.dirname(__file__)


def feats(x, bands):
    """Per band: value at the station (4x4 mean), 64 km patch mean and standard deviation."""
    out = []
    for b in bands:
        a = x[:, :, b].astype(np.float32)
        a = a if b < 6 else (a - 270) / 30
        c = a[..., 14:18, 14:18]
        out += [np.nanmean(c, (-1, -2)), np.nanmean(a, (-1, -2)), np.nanstd(a, (-1, -2))]
    f = np.stack(out, -1)                                  # [N,sites,F]
    eye = np.broadcast_to(np.eye(x.shape[1], dtype=np.float32), (len(x), x.shape[1], x.shape[1]))
    return np.concatenate([np.nan_to_num(f), eye], -1).astype(np.float32)


def auc(y, p):
    order = np.argsort(p)
    rank = np.empty(len(p))
    rank[order] = np.arange(1, len(p) + 1)
    n1 = y.sum()
    return float((rank[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y) - n1)))


def fit(X, y, loss, seeds=5):
    nets = []
    X, y = torch.from_numpy(X), torch.from_numpy(y.astype(np.float32))
    for s in range(seeds):
        torch.manual_seed(s)
        net = nn.Sequential(nn.Linear(X.shape[1], 32), nn.GELU(), nn.Dropout(0.2), nn.Linear(32, 32), nn.GELU(), nn.Linear(32, 1))
        opt = torch.optim.AdamW(net.parameters(), lr=4e-3, weight_decay=0.1)
        for _ in range(300):
            opt.zero_grad()
            loss(net(X)[:, 0], y).backward()
            opt.step()
        nets.append(net.eval())
    return lambda Z: np.mean([n(torch.from_numpy(Z)).detach().numpy()[:, 0] for n in nets], 0)


def main():
    d = np.load(f"{DATA}/dsd.npz")
    res = {"sites": d["sites"].tolist()}
    pred = {}
    for name, bands in (("all16", range(16)), ("ir103", (12,))):
        X = {k: feats(d[f"{k}_x"], bands) for k in ("train", "test")}
        ytr, yte = d["train_y"], d["test_y"]
        # rain / no rain
        mtr = np.isfinite(ytr[..., 0]) & np.isfinite(d["train_x"][:, :, 12, 16, 16])
        mte = np.isfinite(yte[..., 0]) & np.isfinite(d["test_x"][:, :, 12, 16, 16])
        f = fit(X["train"][mtr], ytr[..., 0][mtr] > 0.1, nn.BCEWithLogitsLoss())
        truth = (yte[..., 0][mte] > 0.1).astype(int)
        score = f(X["test"][mte])
        pred[name] = (truth, score, np.broadcast_to(np.arange(len(yte))[:, None], mte.shape)[mte])
        res[name] = {"auc": auc(truth, score), "n": int(len(truth)), "rain_fraction": float(truth.mean())}
        # drop-size parameters in rain
        for j, q in ((1, "Dm_mm"), (2, "log10Nw")):
            a, b = mtr & np.isfinite(ytr[..., j]), mte & np.isfinite(yte[..., j])
            mu = float(ytr[..., j][a].mean())
            g = fit(X["train"][a], ytr[..., j][a] - mu, nn.SmoothL1Loss(beta=0.3))
            res[name][q] = {"mae": float(np.abs(g(X["test"][b]) + mu - yte[..., j][b]).mean()),
                            "mae_climatology": float(np.abs(yte[..., j][b] - np.median(ytr[..., j][a])).mean()),
                            "n_train": int(a.sum()), "n_test": int(b.sum())}
    # bootstrap over hours for the AUC difference
    t, s1, hour = pred["all16"]
    s2 = pred["ir103"][1]
    u = np.unique(hour)
    where = [np.nonzero(hour == h)[0] for h in u]
    rng = np.random.default_rng(0)
    diff = []
    for _ in range(1000):
        ix = np.concatenate([where[i] for i in rng.integers(0, len(u), len(u))])
        diff.append(auc(t[ix], s1[ix]) - auc(t[ix], s2[ix]))
    res["auc_difference_ci"] = [float(v) for v in np.percentile(diff, [2.5, 97.5])]
    os.makedirs(f"{HERE}/results", exist_ok=True)
    json.dump(res, open(f"{HERE}/results/dsd.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
