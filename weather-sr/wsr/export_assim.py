"""Export the trained main-split heads and a set of unseen-station test cases as JSON
so that the dashboard can run inference itself.  Inference only, no training.

    python -m wsr.export_assim --data /tmp/st/stations.npz --out /tmp/demo.json
"""
import argparse
import json

import numpy as np
import torch

from . import st_assim as sa
from . import st_model as sm


def load_models(weights, seed=0):
    static = sm.Head(False, False)
    static.load_state_dict(torch.load(f"{weights}/geo_k{sa.K}_s{seed}.pt", weights_only=True)["state"])
    model = sa.DAHead(sm.Head(False, False), False)
    model.load_state_dict(torch.load(f"{weights}/da_k{sa.K}_s{seed}.pt", weights_only=True)["state"])
    return static.eval(), model.eval()


def layers(net):
    return [{"w": m.weight.detach().tolist(), "b": m.bias.detach().tolist()}
            for m in net if isinstance(m, torch.nn.Linear)]


def rounded(x, d=4):
    a = np.round(np.asarray(x, np.float64), d)
    return np.where(np.isfinite(a), a, None).tolist()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="/tmp/st/stations.npz")
    p.add_argument("--weights", default="weights/assim")
    p.add_argument("--out", required=True)
    p.add_argument("--stations", type=int, default=30)
    p.add_argument("--inits", type=int, default=6)
    a = p.parse_args()
    D = sa.load(a.data, "main")
    static, model = load_models(a.weights)
    te = D.samples("test", np.flatnonzero(D.unseen))
    test_inits = np.unique(te[:, 0].numpy())
    inits = test_inits[np.linspace(0, len(test_inits) - 1, a.inits).astype(int)]
    # stations: unseen, reporting often, spread over nearest-training-station distances
    count = np.bincount(te[:, 2].numpy(), minlength=D.S)
    ok = np.flatnonzero(D.unseen & (count > 0.9 * count.max()))
    ok = ok[np.argsort(D.dist[ok, 0])]
    stations = ok[np.linspace(0, len(ok) - 1, a.stations).astype(int)]
    keep = np.isin(te[:, 0].numpy(), inits) & np.isin(te[:, 2].numpy(), stations)
    idx = te[torch.from_numpy(keep)]
    base, _, _ = sm.features(D, idx, False, False)
    members, y = sm.members_of(D, idx), sm.target_of(D, idx)
    full, ref_static = sa.predict(D, model, idx), sm.predict(D, static, idx)
    with torch.no_grad():
        est, var = model.oi(D, idx)
    T = D.T
    out_st = {}
    for s in stations:
        j = D.nbr[s]
        out_st[str(int(s))] = {
            "id": str(D.ids[s]), "lat": float(D.lat[s]), "lon": float((D.lon[s] + 180) % 360 - 180),
            "elev": float(D.elev[s]), "orog": float(D.orog[s]), "lsm": float(D.lsm[s]),
            "dist": rounded(D.dist[s], 2), "nElev": rounded(D.elev[j], 1), "nLsm": rounded(D.lsm[j]),
            "nOrog": rounded(D.orog[j], 1), "pairKm": rounded(D.pair_km[s], 2),
        }
    cases = []
    for r, (n, k, s) in enumerate(idx.tolist()):
        j = T["nbr"][s]
        cases.append({
            "s": int(s), "init": str(np.datetime64("2022-01-01T00") + int(D.inits[n]) * np.timedelta64(6, "h")),
            "lead": int(D.leads[k]), "obs": round(float(y[r]), 3), "members": rounded(members[r]),
            "base": rounded(base[r], 6), "d0": rounded(T["d0"][n, j]), "bias": rounded(T["bias"][n, k, j]),
            "ref": {"da": rounded(full[r]), "static": rounded(ref_static[r]), "explained": rounded(var[r], 5)},
        })
    with open(a.out, "w") as f:
        json.dump({"oi": {k: v.tolist() for k, v in model.oi.state_dict().items()},
                   "static": layers(static.net), "da": layers(model.net),
                   "quantiles": sm.gaussian_quantiles(members.shape[1]).tolist(),
                   "stations": out_st, "cases": cases}, f, separators=(",", ":"), allow_nan=False)
    print(len(cases), "cases")


if __name__ == "__main__":
    main()
