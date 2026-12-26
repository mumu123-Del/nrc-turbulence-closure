"""OMNI-Δ2 (PREREGISTRATION_v2.md): terrain + satellite-advection features, network + LightGBM blend, conformal shift.

    python model2.py        (after model.py, which writes the v1 predictions used for H8)
"""
import json
import os

import lightgbm as lgb
import numpy as np
import torch

import model as M
from common import DATA, LEADS, QS

HERE = os.path.dirname(os.path.abspath(__file__))
NT, NA = 6, 4          # terrain and advection columns appended (in this order) to the end of x
V = 10                 # search radius of the block matching, pixels of ~4 km


def advection(sat):
    """sat: [N,S,2,16,16,16] (now, one hour before).  Returns [N,S,L,4] from the 10.3 um band (slot 13)."""
    now, old = sat[:, :, 0, 12].astype(np.float32), sat[:, :, 1, 12].astype(np.float32)
    N, S = now.shape[:2]
    best = np.full((N, S), np.inf, np.float32)
    vy, vx = np.zeros((N, S), int), np.zeros((N, S), int)
    shifts = [(a, b) for a in range(-V, V + 1) for b in range(-V, V + 1) if (16 - abs(a)) * (16 - abs(b)) >= 64]
    for a, b in sorted(shifts, key=lambda s: s[0] ** 2 + s[1] ** 2):   # ties go to the smallest motion
        cur = now[..., max(a, 0):16 + min(a, 0), max(b, 0):16 + min(b, 0)]
        pre = old[..., max(-a, 0):16 + min(-a, 0), max(-b, 0):16 + min(-b, 0)]
        d = cur - pre
        d = d - d.mean((-1, -2), keepdims=True)          # ignore uniform warming/cooling
        e = (d * d).mean((-1, -2))
        m = e < best - 1e-3
        best[m], vy[m], vx[m] = e[m], a, b
    ok = np.isfinite(best)
    centre = now[..., 7:9, 7:9].mean((-1, -2))
    out = np.zeros((N, S, len(LEADS), NA), np.float32)
    ii, ss = np.meshgrid(np.arange(N), np.arange(S), indexing="ij")
    for li, lead in enumerate(LEADS):
        r, c = np.round(7.5 - vy * lead).astype(int), np.round(7.5 - vx * lead).astype(int)
        inside = ok & (r >= 0) & (r < 16) & (c >= 0) & (c < 16)
        val = now[ii, ss, np.clip(r, 0, 15), np.clip(c, 0, 15)]
        out[:, :, li, 0] = np.where(inside, np.nan_to_num(val - centre) / 10, 0)
        out[:, :, li, 1] = inside
    out[..., 2] = (np.hypot(vy, vx) * ok / V)[:, :, None]
    out[..., 3] = np.nan_to_num(np.sqrt(np.where(ok, best, 0)) / 10)[:, :, None]
    return out


def data():
    D = M.Data()
    sat = np.load(f"{DATA}/ds.npz")["sat"]
    adv = advection(sat)
    del sat
    terr = np.nan_to_num(np.load(f"{DATA}/terrain.npy"))
    N, S, L = D.x.shape[:3]
    D.x = np.concatenate([D.x, np.broadcast_to(terr[None, :, None], (N, S, L, NT)), adv], -1).astype(np.float32)
    return D


def drop(D, columns):
    E = M.Data.__new__(M.Data)
    E.__dict__.update(D.__dict__)
    E.x = D.x.copy()
    E.x[..., columns] = 0
    return E


def table(D, ix, flag):
    """Flat feature table for the boosted trees."""
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    sat = D.sat[i, s].astype(np.float32) / 25
    f = flag.astype(np.float32)[:, None]
    return np.concatenate([D.x[i, s, l], D.own[i, s, l] * f, f, D.nbr_mean[i, s][:, None], D.nbr[i, s][:, :4, 0],
                           sat[:, :, 7:9, 7:9].mean((2, 3)), sat.mean((2, 3)), D.c3d[i, s], D.aero[i, s, l],
                           D.static[s]], 1)


def gbm(D):
    tr, va = D.index("train", seen_only=True), D.index("val", seen_only=True)
    two = lambda ix: (np.concatenate([ix, ix]), np.repeat([1.0, 0.0], len(ix)))
    res = lambda ix: D.y[ix[:, 0], ix[:, 1], ix[:, 2]] - D.wn[ix[:, 0], ix[:, 1], ix[:, 2], 2]
    (a, fa), (b, fb) = two(tr), two(va)
    Xa, Xb, ya, yb = table(D, a, fa), table(D, b, fb), res(a), res(b)
    models = []
    for q in QS:
        p = dict(objective="quantile", alpha=q, learning_rate=0.02, num_leaves=15, min_data_in_leaf=200,
                 feature_fraction=0.6, bagging_fraction=0.7, bagging_freq=1, lambda_l2=5.0, num_threads=4,
                 verbosity=-1, seed=0)
        m = lgb.train(p, lgb.Dataset(Xa, ya), 1500, valid_sets=[lgb.Dataset(Xb, yb)],
                      callbacks=[lgb.early_stopping(100, verbose=False)])
        m.save_model(f"{HERE}/weights/gbm_{int(q * 100)}.txt", num_iteration=m.best_iteration)
        models.append(m)
        print("gbm", q, m.best_iteration, flush=True)
    return models


def gbm_predict(models, D, ix, flag):
    X = table(D, ix, np.full(len(ix), flag))
    q = np.stack([m.predict(X, num_iteration=m.best_iteration) for m in models], 1)
    q = np.sort(q + D.wn[ix[:, 0], ix[:, 1], ix[:, 2], 2:3], 1)
    return q.astype(np.float32)


def test_ix(D, track):
    return D.index("test", seen_only=track == "known", unseen_only=track == "unseen")


def main():
    torch.set_num_threads(4)
    D = data()
    FLAG = {"known": 1.0, "unseen": 0.0}
    base = D.x.shape[-1] - NT - NA
    variants = {"v2net": D, "v2net_noterrain": drop(D, slice(base, base + NT)),
                "v2net_noadv": drop(D, slice(base + NT, None))}
    np.savez_compressed(f"{HERE}/results/v2_extra_inputs.npz", extra=D.x[D.split == "test"][..., base:])
    va = D.index("val", seen_only=True)              # unseen stations' labels are never used, also not here
    yv = D.y[va[:, 0], va[:, 1], va[:, 2]]
    preds = {t: {} for t in FLAG}
    val_net = {t: 0 for t in FLAG}
    for name, E in variants.items():
        acc = {t: 0 for t in FLAG}
        for seed in M.SEEDS:
            net, hist = M.train(E, name, seed)
            for t, f in FLAG.items():
                acc[t] = acc[t] + M.predict(net, E, test_ix(E, t), f) / len(M.SEEDS)
                if name == "v2net":
                    val_net[t] = val_net[t] + M.predict(net, E, va, f) / len(M.SEEDS)
            print(name, seed, "best val", min(hist), flush=True)
        for t in FLAG:
            preds[t][name] = acc[t]
    models = gbm(D)
    val_gbm = {t: gbm_predict(models, D, va, f) for t, f in FLAG.items()}
    for t, f in FLAG.items():
        preds[t]["gbm"] = gbm_predict(models, D, test_ix(D, t), f)
    # one blend weight, chosen on validation
    score = lambda w: sum(a * M.crps((1 - w) * val_net[t] + w * val_gbm[t], yv).mean()
                          for t, a in (("known", 0.75), ("unseen", 0.25)))
    w = float(min(np.linspace(0, 1, 21), key=score))
    shifts = {}
    for t in FLAG:
        blend = (1 - w) * val_net[t] + w * val_gbm[t]
        sh = np.zeros((len(LEADS), len(QS)), np.float32)
        for li in range(len(LEADS)):
            m = va[:, 2] == li
            for k, q in enumerate(QS):
                sh[li, k] = np.quantile(yv[m] - blend[m, k], q)
        ix = test_ix(D, t)
        b = (1 - w) * preds[t]["v2net"] + w * preds[t]["gbm"]
        preds[t]["v2_nocal"] = b.astype(np.float32)
        preds[t]["v2"] = np.sort(b + sh[ix[:, 2]], 1).astype(np.float32)
        shifts[t] = sh.round(3).tolist()

    v1 = np.load(f"{HERE}/results/test_predictions.npz")
    res = {"blend_weight_gbm": w, "conformal_shift": shifts, "tracks": {}}
    dump = {}
    for t in FLAG:
        ix = test_ix(D, t)
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        y = D.y[i, s, l]
        assert np.array_equal(v1[f"{t}_station"], s) and np.allclose(v1[f"{t}_y"], y)
        models_t = {"wn3": D.wn[i, s, l], "linear": v1[f"{t}_linear"], "v1": v1[f"{t}_full"], **preds[t]}
        c = {k: M.crps(v, y) for k, v in models_t.items()}
        groups = {"all": np.ones(len(y), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)},
                  "us": D.region[s] == "us", "asia": D.region[s] == "asia"}
        out = {}
        for g, m in groups.items():
            out[g] = {k: M.summarise(v[m], y[m]) for k, v in models_t.items()}
            out[g]["n"] = int(m.sum())
            pairs = [("v2", "wn3"), ("v2", "v1"), ("v2", "linear"), ("v2", "v2_nocal"), ("v2net", "v2net_noterrain"),
                     ("v2net", "v2net_noadv")]
            out[g]["diff_ci"] = {f"{a}-{b}": [float((c[a][m] - c[b][m]).mean())] + M.boot(c[a][m] - c[b][m], i[m])
                                 for a, b in pairs}
        res["tracks"][t] = out
        dump.update({f"{t}_{k}": v.astype(np.float32) for k, v in preds[t].items()})
        for g, o in out.items():
            print(t, g, o["n"], {k: round(v["crps"], 3) for k, v in o.items() if k not in ("n", "diff_ci")}, flush=True)
    np.savez_compressed(f"{HERE}/results/v2_predictions.npz", **dump)
    json.dump(res, open(f"{HERE}/results/results_v2.json", "w"), indent=1)


if __name__ == "__main__":
    main()
