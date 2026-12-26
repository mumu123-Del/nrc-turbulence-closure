"""24 h intensity evolution (H5-H7).  Train <=2021, val 2022, test 2023-2024.
usage: python intensity.py MAIN_VARIANT     (network used for 3-D features and as pretrained encoder)"""
import json, os, sys, time
import numpy as np
import torch
import torch.nn as nn
import lightgbm as lgb
from common import Data, block, WCMAX
from net import UNet, pooled
from fetch_aod import key_of

HERE = os.path.dirname(os.path.abspath(__file__))
AOD = os.environ.get("EYE_AOD", "/tmp/w/aod")


def track_features(D):
    m = D.meta
    v, p, lat, lon, dist, u, w = m[:, :7].T
    ic = np.where(m[:, 7:11] < -900, np.nan, m[:, 7:11])
    month = (D.time.astype("datetime64[s]").astype("datetime64[M]").astype(int) % 12) / 12 * 2 * np.pi
    p = np.where(p < 800, np.nan, p)
    return np.stack([v, p, np.abs(lat), np.sin(np.radians(lon)), np.cos(np.radians(lon)), (lat < 0), dist,
                     np.where(u < -900, np.nan, u), np.where(w < -900, np.nan, w), np.sin(month), np.cos(month),
                     *ic.T], 1).astype(np.float32)


def aod_features(D):
    cache = f"{HERE}/data/aod_features.npz"
    if os.path.exists(cache):
        c = np.load(cache)
        if np.array_equal(c["name"], D.name):
            return c["f"]
    F = np.full((len(D.name), 16), np.nan, np.float32)
    glat, glon = 89.5 - np.arange(180), 0.5 + np.arange(360)
    for i, n in enumerate(D.name):
        f = f"{AOD}/{key_of(n)}.npy"
        if D.year[i] < 2021 or not os.path.exists(f):
            continue
        a = np.load(f).astype(np.float32)
        lat, lon, u, v = D.meta[i, 2], D.meta[i, 3] % 360, D.meta[i, 5], D.meta[i, 6]
        dy = glat[:, None] - lat
        dx = ((glon[None, :] - lon + 180) % 360 - 180) * np.cos(np.radians(lat))
        dy, dx = np.broadcast_arrays(dy, dx)
        r = np.hypot(dx, dy)
        ring = (r >= 3) & (r < 10)
        heading = np.arctan2(v, u) if u > -900 else 0.0
        ahead = dx * np.cos(heading) + dy * np.sin(heading) > 0
        poleward = dy * np.sign(lat) > 0
        areas = [r < 3, ring, ring & ahead, ring & ~ahead, ring & poleward, ring & ~poleward, ring & (dx > 0), ring & (dx < 0)]
        F[i] = [a[c][s].mean() for c in (0, 1) for s in areas]
    np.savez_compressed(cache, f=F, name=D.name)
    return F


@torch.no_grad()
def structure_features(D, variant):
    net = UNet()
    net.load_state_dict({k: a.float() for k, a in torch.load(f"{HERE}/weights/{variant}_0.pt").items()})
    net.eval()
    r = np.hypot(*np.meshgrid((np.arange(48) - 23.5) * 6, (np.arange(48) - 23.5) * 6))
    R = torch.stack([torch.from_numpy((r >= a) & (r < b)).float() for a, b in
                     ((0, 24), (24, 48), (48, 72), (72, 96), (96, 120), (120, 144))])
    R /= R.sum((1, 2), keepdim=True)
    out = []
    for b in range(0, len(D.name), 64):
        x = D.inputs(np.arange(b, min(b + 64, len(D.name))), variant)
        prof = torch.einsum("blyx,kyx->blk", net(x)[:, :12].clamp(0, WCMAX), R)
        out.append(torch.cat([prof.flatten(1), pooled(net.encode(x)[-1])], 1).numpy())
    return np.concatenate(out)


def gbm(X, y, tr, va=None, rounds=None):
    best = None
    for leaves, lr in ((7, 0.02), (15, 0.02), (31, 0.02)) if va is not None else (rounds[1],):
        par = dict(objective="mae", num_leaves=leaves, learning_rate=lr, min_data_in_leaf=40, feature_fraction=0.6,
                   bagging_fraction=0.8, bagging_freq=1, lambda_l2=2.0, verbosity=-1, seed=0, num_threads=2)
        if va is not None:
            m = lgb.train(par, lgb.Dataset(X[tr], y[tr]), 3000, valid_sets=[lgb.Dataset(X[va], y[va])],
                          callbacks=[lgb.early_stopping(80, verbose=False)])
            s = float(np.abs(m.predict(X[va]) - y[va]).mean())
            if best is None or s < best[0]:
                best = (s, m, (m.best_iteration, (leaves, lr)))
        else:
            m = lgb.train(par, lgb.Dataset(X[tr], y[tr]), rounds[0])
            best = (None, m, rounds)
    return best


class Head(nn.Module):
    def __init__(s, variant, pretrained, nmeta):
        super().__init__()
        s.u = UNet()
        if pretrained:
            s.u.load_state_dict({k: a.float() for k, a in torch.load(f"{HERE}/weights/{variant}_0.pt").items()})
        s.mlp = nn.Sequential(nn.Linear(288 + nmeta, 64), nn.SiLU(), nn.Dropout(0.3), nn.Linear(64, 1))

    def forward(s, x, meta):
        return s.mlp(torch.cat([pooled(s.u.encode(x)[-1]), meta], 1))[:, 0]


def finetune(D, variant, pretrained, seed, meta, y, tr, va, te, minutes):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    net = Head(variant, pretrained, meta.shape[1])
    E = 18
    steps = len(tr) // 64
    opt = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=0.05)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 1e-3, total_steps=E * steps, pct_start=0.15)
    mt, yt = torch.from_numpy(meta), torch.from_numpy(y.astype(np.float32))

    def pred(ix):
        net.eval()
        with torch.no_grad():
            return np.concatenate([net(D.inputs(ix[b:b + 128], variant), mt[ix[b:b + 128]]).numpy() * 15
                                   for b in range(0, len(ix), 128)])

    best, t0 = (1e9, None), time.time()
    for ep in range(E):
        net.train()
        perm = rng.permutation(tr)
        for b in range(steps):
            i = np.sort(perm[b * 64:(b + 1) * 64])
            x = torch.rot90(D.inputs(i, variant), int(rng.integers(4)), (2, 3))
            loss = nn.functional.smooth_l1_loss(net(x, mt[i]), yt[i] / 15, beta=0.3)
            opt.zero_grad()
            loss.backward()
            opt.step()
            sch.step()
        s = float(np.abs(pred(va) - y[va]).mean())
        print("finetune", pretrained, seed, ep, round(s, 3), round(time.time() - t0), flush=True)
        if s < best[0]:
            best = (s, pred(te))
        if time.time() - t0 > minutes * 60:
            break
    return best


def main(variant):
    torch.set_num_threads(2)
    D = Data()
    y = D.meta[:, 15].astype(np.float32)
    ok = y > -900
    tr, va, te = (np.nonzero(ok & (D.split == k))[0] for k in (0, 1, 2))
    T = track_features(D)
    S = structure_features(D, variant)
    A = aod_features(D)
    res = {"n": [len(tr), len(va), len(te)], "variant": variant}
    P = {"zero_change": np.zeros(len(te))}
    rounds = {}
    for name, X in (("track", T), ("track+3d", np.concatenate([T, S], 1))):
        s, m, rounds[name] = gbm(X, y, tr, va)
        P[name] = m.predict(X[te])
        res[f"val_{name}"] = s
    # aerosol: GEFS-Aerosol exists from late 2020 only -> train 2021-2022, rounds fixed from the runs above
    tra = np.nonzero(ok & (D.year >= 2021) & (D.year <= 2022) & np.isfinite(A[:, 0]))[0]
    tea = np.isfinite(A[te, 0])
    res["n_aerosol"] = [len(tra), int(tea.sum())]
    for name, X, rd in (("track_21", T, "track"), ("track+aod_21", np.concatenate([T, A], 1), "track"),
                        ("track+3d_21", np.concatenate([T, S], 1), "track+3d"),
                        ("track+3d+aod_21", np.concatenate([T, S, A], 1), "track+3d")):
        P[name] = gbm(X, y, tra, rounds=rounds[rd])[1].predict(X[te])
    mu, sd = np.nanmean(T[tr], 0), np.nanstd(T[tr], 0) + 1e-6
    Z = (T - mu) / sd
    meta = np.concatenate([np.nan_to_num(Z), np.isnan(Z)], 1).astype(np.float32)
    for pre in (True, False):
        runs = [finetune(D, variant, pre, s, meta, y, tr, va, te, 3.2) for s in (0, 1)]
        name = "cnn_pretrained" if pre else "cnn_scratch"
        P[name] = np.mean([r[1] for r in runs], 0)
        res[f"val_{name}"] = float(np.mean([r[0] for r in runs]))
    sid, yt = D.sid[te], y[te]
    err = {k: np.abs(v - yt) for k, v in P.items()}
    res["mae_kt"] = {k: float(e.mean()) for k, e in err.items()}
    ri = np.abs(yt) >= 30
    res["mae_kt_rapid_change"] = {"n": int(ri.sum()), **{k: float(e[ri].mean()) for k, e in err.items()}}
    res["H5_track3d_minus_track"] = block(sid, err["track+3d"] - err["track"])
    res["H6_pretrained_minus_scratch"] = block(sid, err["cnn_pretrained"] - err["cnn_scratch"])
    res["H7_aod_minus_noaod"] = block(sid[tea], (err["track+aod_21"] - err["track_21"])[tea])
    res["H7b_3daod_minus_3d"] = block(sid[tea], (err["track+3d+aod_21"] - err["track+3d_21"])[tea])
    os.makedirs(f"{HERE}/results", exist_ok=True)
    json.dump(res, open(f"{HERE}/results/results_intensity.json", "w"), indent=1)
    np.savez_compressed(f"{HERE}/results/intensity_test_predictions.npz", sid=sid, y=yt, name=D.name[te], **P)
    print(json.dumps(res))


if __name__ == "__main__":
    main(sys.argv[1])
