"""H12 / H13 (PREREGISTRATION_v2.md): 16 ABI bands + 1 h change + GEFS aerosol versus 16 bands alone.

    python dsd2.py fetch    previous-hour patches and aerosol at the disdrometers (needs dsd.npz)
    python dsd2.py          train 2024, test Jan-Mar 2025
"""
import datetime as dt
import json
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import torch.nn as nn

from common import DATA, UTC
from dsd_model import auc, feats, fit

HERE = os.path.dirname(os.path.abspath(__file__))


def fetch():
    import fetch_aero
    from fetch_dsd import SITES, patches

    d = np.load(f"{DATA}/dsd.npz")
    fetch_aero.LAT = np.array([v[0] for v in SITES.values()])
    fetch_aero.LON = np.array([v[1] for v in SITES.values()]) % 360
    out = {}
    for split in ("train", "test"):
        ts = [dt.datetime.fromtimestamp(int(t), UTC).replace(tzinfo=None) for t in d[f"{split}_t"]]

        def prev(t):
            try:
                return patches(t - dt.timedelta(hours=1)).astype(np.float16)
            except Exception as e:
                print("FAILED sat", t, repr(e)[:100], flush=True)
                return np.full((len(SITES), 16, 32, 32), np.nan, np.float16)

        def aero(t):
            c = t - dt.timedelta(hours=6)
            c = c.replace(hour=c.hour // 6 * 6)
            try:
                return fetch_aero.valid(c, t)
            except Exception as e:
                print("FAILED aero", t, repr(e)[:100], flush=True)
                return np.full((len(SITES), 3), np.nan, np.float32)

        with ThreadPoolExecutor(4) as ex:
            out[f"{split}_aero"] = np.stack(list(ex.map(aero, ts)))
        print(split, "aerosol done", flush=True)
        with ThreadPoolExecutor(2) as ex:
            out[f"{split}_prev"] = np.stack(list(ex.map(prev, ts)))
        print(split, "previous hour done", flush=True)
    np.savez(f"{DATA}/dsd2.npz", **out)


def main():
    d, e = np.load(f"{DATA}/dsd.npz"), np.load(f"{DATA}/dsd2.npz")

    def build(k):
        now = feats(d[f"{k}_x"], range(16))
        before = feats(e[f"{k}_prev"], range(16))
        sites = d[f"{k}_x"].shape[1]
        change = now[..., :-sites] - before[..., :-sites]
        a = e[f"{k}_aero"].astype(np.float32)
        a = np.concatenate([np.log1p(a[..., :2] * 5), np.log1p(a[..., 2:] * 1e9 / 10)], -1)
        return now, np.concatenate([now, change, np.nan_to_num(a)], -1).astype(np.float32)

    X = {k: build(k) for k in ("train", "test")}
    ytr, yte = d["train_y"], d["test_y"]
    mtr = np.isfinite(ytr[..., 0]) & np.isfinite(d["train_x"][:, :, 12, 16, 16])
    mte = np.isfinite(yte[..., 0]) & np.isfinite(d["test_x"][:, :, 12, 16, 16])
    res, scores = {}, {}
    truth = (yte[..., 0][mte] > 0.1).astype(int)
    for j, name in enumerate(("bands16", "bands16_change_aerosol")):
        f = fit(X["train"][j][mtr], ytr[..., 0][mtr] > 0.1, nn.BCEWithLogitsLoss())
        scores[name] = f(X["test"][j][mte])
        a, b = mtr & np.isfinite(ytr[..., 1]), mte & np.isfinite(yte[..., 1])
        mu = float(ytr[..., 1][a].mean())
        g = fit(X["train"][j][a], ytr[..., 1][a] - mu, nn.SmoothL1Loss(beta=0.3))
        err = np.abs(g(X["test"][j][b]) + mu - yte[..., 1][b])
        err0 = np.abs(mu - yte[..., 1][b])
        hb = np.broadcast_to(np.arange(len(yte))[:, None], b.shape)[b]
        res[name] = {"auc": auc(truth, scores[name]), "n": int(len(truth)), "Dm_mae": float(err.mean()),
                     "Dm_mae_train_mean": float(err0.mean()), "Dm_n": int(b.sum()),
                     "Dm_diff_ci": ci(lambda ix, x=err - err0: x[ix].mean(), hb)}
    hour = np.broadcast_to(np.arange(len(yte))[:, None], mte.shape)[mte]
    res["auc_difference_ci"] = ci(lambda ix: auc(truth[ix], scores["bands16_change_aerosol"][ix])
                                  - auc(truth[ix], scores["bands16"][ix]), hour)
    json.dump(res, open(f"{HERE}/results/dsd_v2.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


def ci(stat, group, n=1000):
    """95 % interval, resampling whole hours."""
    u = np.unique(group)
    where = [np.nonzero(group == h)[0] for h in u]
    rng = np.random.default_rng(0)
    v = [stat(np.concatenate([where[i] for i in rng.integers(0, len(u), len(u))])) for _ in range(n)]
    return [float(x) for x in np.percentile(v, [2.5, 97.5])]


if __name__ == "__main__":
    fetch() if sys.argv[1:] == ["fetch"] else main()
