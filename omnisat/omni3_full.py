"""EXPLORATORY (the test period had already been looked at): the OMNI-3 method on ALL initialisations, with exactly the
training data and test samples of the folk-branch OMNI-2.  No auxiliary stations (only 50 inits have them).

    mkdir -p /tmp/folk; for f in data/trainval_inputs results/test_inputs results/test_predictions2; do
        git show origin/folk:omnisat/$f.npz > /tmp/folk/$(basename $f).npz; done
    python omni3_full.py /tmp/folk                  # train
    OMNI3_VERIFY=1 python omni3_full.py /tmp/folk   # inference-only check
(OMNI_DATA must hold obs.npz, e.g. OMNI_DATA=data.)
"""
import json
import os
import sys
from types import SimpleNamespace

import lightgbm as lgb
import numpy as np
import torch

import model as M
import model3 as M3
from common import DATA, LEADS, QS, stations

HERE = os.path.dirname(os.path.abspath(__file__))


def load(folder):
    a, b = np.load(f"{folder}/trainval_inputs.npz"), np.load(f"{folder}/test_inputs.npz")
    D = {k: np.concatenate([a[k], b[k]]) for k in M.PACK + ("init", "split") if k != "static"}
    st = stations()
    S, K = len(st), M3.K
    o = np.load(f"{DATA}/obs.npz")
    obs, hr = o["v"], (D["init"] // 3600 - int(o["h0"])).astype(int)
    lat, lon = np.array([s["lat"] for s in st]), np.array([s["lon"] for s in st])
    elev = np.array([s["elev"] for s in st], float)
    T = obs[..., 0]
    now = T[:, hr].T
    inno = np.where(np.isfinite(now), D["inno"], np.nan)
    prev = now - inno
    G = M3.Dense.__new__(M3.Dense)
    G.S0 = G.S = S
    G.unseen, G.region, G.split, G.init = b["unseen"], b["region"], D["split"], D["init"]
    for k in ("x", "own", "wn", "y", "inno"):
        setattr(G, k, D[k])
    xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                    np.cos(np.radians(lat)) * np.sin(np.radians(lon)), np.sin(np.radians(lat))], 1) * 6371
    dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1))
    d2 = dist.copy()
    d2[:, G.unseen] = 1e9
    d2[d2 < 1.0] = 1e9
    G.nb = np.argsort(d2, 1)[:, :K]
    dk = np.take_along_axis(dist, G.nb, 1)
    G.dk = dk.astype(np.float32)
    N = len(D["init"])
    ni = inno[:, G.nb]
    g = lambda v: np.broadcast_to(v[None], (N, S, K))
    G.tok = M3.nz(np.stack([ni / 3, np.isfinite(ni) * 1.0, g(dk / 200), g((lat[G.nb] - lat[:, None]) / 2),
                            g((lon[G.nb] - lon[:, None]) * np.cos(np.radians(lat))[:, None] / 2),
                            g((elev[G.nb] - elev[:, None]) / 500), (now - T[:, hr - 3].T)[:, G.nb] / 4,
                            (prev[:, G.nb] - prev[:, :, None]) / 4, obs[:, hr, 2].T[:, G.nb] / 5], -1)).astype(np.float16)
    tr, seen, best = G.split == "train", ~G.unseen, None
    for Ls in (80.0, 150.0, 300.0):
        for r in (0.3, 1.0):
            oi, var = G._oi(ni, dist, elev, Ls, r)
            m = np.isfinite(inno[tr][:, seen])
            mse = float((((oi[tr][:, seen] - np.nan_to_num(inno[tr][:, seen])) ** 2) * m).sum() / m.sum())
            if best is None or mse < best[0]:
                best = (mse, Ls, r, oi, var)
    G.oi, G.oivar = best[3], best[4]
    sat = D["sat"]
    b13 = sat[:, :, 12].astype(np.float32) / 25 * 30 + 270
    old = b13 - sat[:, :, 16 + 12].astype(np.float32) / 25 * 8
    raw = np.zeros((N, S, 2, 13, 16, 16), np.float16)
    raw[:, :, 0, 12], raw[:, :, 1, 12] = b13, old
    raw[:, :, :, 12][np.broadcast_to((sat[:, :, 32] == 0)[:, :, None], raw[:, :, :, 12].shape)] = np.nan
    Md = SimpleNamespace(S0=S, variant="full", sat=sat, c3d=D["c3d"], aero=D["aero"], static=b["static"])
    Md.mot, Md.adv = M3.motion(raw)
    return G, Md


def main(folder):
    torch.set_num_threads(4)
    G, Md = load(folder)
    FLAG, WHO = {"known": 1.0, "unseen": 0.0}, {"known": "seen", "unseen": "unseen"}
    test = {t: G.index("test", w) for t, w in WHO.items()}
    va, tr = G.index("val", "seen"), G.index("train", "seen")
    yva = G.y[va[:, 0], va[:, 1], va[:, 2]]
    net_t, net_v = {t: 0 for t in FLAG}, {t: 0 for t in FLAG}
    for seed in M3.SEEDS:
        torch.manual_seed(seed)
        net = M3.make_net(G, Md)
        if os.environ.get("OMNI3_VERIFY"):
            net.load_state_dict(torch.load(f"{HERE}/weights/omni3full_{seed}.pt"))
        else:
            M3.fit_or_load(f"{HERE}/weights/omni3full_{seed}.pt", net, G, Md, tr, seed, 10, 256, 2e-3, f"full-data{seed}")
        for t, f in FLAG.items():
            net_t[t] = net_t[t] + M3.predict(net, G, Md, test[t], f) / len(M3.SEEDS)
            net_v[t] = net_v[t] + M3.predict(net, G, Md, va, f) / len(M3.SEEDS)
    # LightGBM: same code as model3.gbm; weights go to their own folder
    verify = bool(os.environ.get("OMNI3_VERIFY"))  # inference only: saved trees and nets, compare, write nothing
    if verify:
        models = [lgb.Booster(model_file=f"{HERE}/weights/full_data/weights/omni3_gbm_{int(q * 100)}.txt") for q in QS]
    else:
        keep, M3.HERE = M3.HERE, f"{HERE}/weights/full_data"
        os.makedirs(f"{M3.HERE}/weights", exist_ok=True)
        models = M3.gbm(G, Md)
        M3.HERE = keep
    gbm_v = {t: M3.gbm_predict(models, G, Md, va, f) for t, f in FLAG.items()}
    score = lambda w: sum(c * M.crps((1 - w) * net_v[t] + w * gbm_v[t], yva).mean()
                          for t, c in (("known", 0.75), ("unseen", 0.25)))
    w = float(min(np.linspace(0, 1, 21), key=score))
    ref = np.load(f"{folder}/test_predictions2.npz")
    out, dump = {"blend_weight_gbm": w}, {}
    for t, f in FLAG.items():
        ix = test[t]
        i, s, l = ix.T
        y = G.y[i, s, l]
        assert np.array_equal(ref[f"{t}_station"], s) and np.allclose(ref[f"{t}_y"], y)
        blend = (1 - w) * net_v[t] + w * gbm_v[t]
        sh = np.stack([[np.quantile(yva[va[:, 2] == li] - blend[va[:, 2] == li, k], q) for k, q in enumerate(QS)]
                       for li in range(len(LEADS))]).astype(np.float32)
        q = np.sort((1 - w) * net_t[t] + w * M3.gbm_predict(models, G, Md, ix, f) + sh[l], 1).astype(np.float32)
        mods = {"wn3": G.wn[i, s, l], "v1": ref[f"{t}_v1"], "omni2": ref[f"{t}_omni2"], "omni3_full": q,
                "mean_2_3": (q + ref[f"{t}_omni2"]) / 2}
        c = {k: M.crps(v, y) for k, v in mods.items()}
        groups = {"all": np.ones(len(y), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)}}
        out[t] = {g: dict(n=int(m.sum()), crps={k: round(float(v[m].mean()), 4) for k, v in c.items()},
                          diff_ci={f"{a}-{b}": [round(float((c[a][m] - c[b][m]).mean()), 4)] +
                                   [round(v, 4) for v in M.boot(c[a][m] - c[b][m], i[m])]
                                   for a, b in (("omni3_full", "wn3"), ("omni3_full", "omni2"), ("mean_2_3", "omni2"))})
                  for g, m in groups.items()}
        dump[f"{t}_omni3_full"] = q
        for g, v in out[t].items():
            print(t, g, v["n"], v["crps"], v["diff_ci"], flush=True)
    if verify:
        saved = np.load(f"{HERE}/results/omni3_full_predictions.npz")
        worst = max(float(np.abs(dump[k] - saved[k]).max()) for k in dump)
        print("max |re-inferred - committed|", worst, "VERIFIED" if worst < 0.05 else "MISMATCH")
        return
    np.savez_compressed(f"{HERE}/results/omni3_full_predictions.npz", **dump)
    json.dump(out, open(f"{HERE}/results/omni3_full.json", "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
