"""OMNI-Δ: observation-anchored multimodal correction on top of WeatherNext 3.

    python model.py            train all variants (3 seeds) and evaluate on the test period
"""
import json
import os
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from common import DATA, LEADS, QS, stations

HERE = os.path.dirname(__file__)
ST = stations()
S, K = len(ST), 8
QT = torch.tensor(QS)
VARIANTS = ("full", "nosat", "noaero", "nostatic", "nonbr", "noinnov")
SEEDS = (0, 1, 2)


class Data:
    def __init__(self):
        d = np.load(f"{DATA}/ds.npz")
        o = np.load(f"{DATA}/obs.npz")
        obs, h0 = o["v"], int(o["h0"])
        self.split, self.init = d["split"], d["init"]
        N, L = len(self.init), len(LEADS)
        hr = (self.init // 3600 - h0).astype(int)
        lat, lon = np.array([s["lat"] for s in ST]), np.array([s["lon"] for s in ST])
        elev = np.array([s["elev"] for s in ST], float)
        self.unseen = np.array([s["unseen"] for s in ST])
        self.region = np.array([s["region"] for s in ST])
        T = obs[..., 0]
        wn = d["wn"].astype(np.float32)                  # [N,S,L,5]
        self.wn, p50 = wn, wn[..., 2]
        self.y = np.stack([T[:, hr + l].T for l in LEADS], -1).astype(np.float32)  # [N,S,L]
        now, prev = T[:, hr].T, d["prev"]               # [N,S]
        inno = now - prev                                # latest WN3 error, known at t0
        nz = lambda a: np.nan_to_num(a, nan=0.0).astype(np.float32)
        own = []
        lead_ix = np.broadcast_to(np.arange(L), (N, S, L))
        for li, l in enumerate(LEADS):
            own.append(np.stack([
                inno / 3, np.isfinite(inno) * 1.0,
                (now - p50[:, :, li]) / 8,
                (now - T[:, hr - 1].T) / 2, (now - T[:, hr - 3].T) / 4,
                (T[:, hr + l - 24].T - p50[:, :, li]) / 5,      # same valid hour yesterday (<= t0)
                (now - obs[:, hr, 1].T) / 8, obs[:, hr, 2].T / 5], -1))
        self.own = nz(np.stack(own, 2))                 # [N,S,L,8]
        self.inno = nz(inno)
        vt = self.init[:, None] + np.array(LEADS) * 3600  # [N,L]
        solar = (vt[:, None, :] / 3600 % 24 + lon[None, :, None] / 15) / 24 * 2 * np.pi
        doy = ((vt[:, None, :] / 86400) % 365.25) / 365.25 * 2 * np.pi
        doy = np.broadcast_to(doy, solar.shape)
        const = lambda v: np.broadcast_to(v[None, :, None], (N, S, L))
        f = [np.sin(solar), np.cos(solar), np.sin(doy), np.cos(doy), const(lat / 45), const(np.cos(np.radians(lon))),
             const(np.sin(np.radians(lon))), const(elev / 1000), const((self.region == "asia") * 1.0),
             p50 / 20, d["wind"] / 5, d["cloud"] / 100]
        f += [(wn[..., i] - p50) / 2 for i in (0, 1, 3, 4)]
        f += [(prev[:, :, None] - p50) / 5]
        f += [(lead_ix == i) * 1.0 for i in range(L)]
        self.x = nz(np.stack(f, -1))
        # neighbours: nearest SEEN stations (never the target itself), with their latest WN3 error
        xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                        np.cos(np.radians(lat)) * np.sin(np.radians(lon)), np.sin(np.radians(lat))], 1) * 6371
        dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1))
        dist[:, self.unseen] = 1e9
        np.fill_diagonal(dist, 1e9)
        self.nb = np.argsort(dist, 1)[:, :K]             # [S,K]
        dk = np.take_along_axis(dist, self.nb, 1)
        geom = np.stack([dk / 300, (lat[self.nb] - lat[:, None]) / 3, (lon[self.nb] - lon[:, None]) / 3,
                         (elev[self.nb] - elev[:, None]) / 500], -1)
        ni = inno[:, self.nb]                            # [N,S,K]
        self.nbr = nz(np.concatenate([np.stack([ni / 3, np.isfinite(ni) * 1.0, np.broadcast_to(dk[None] / 1000, ni.shape)], -1),
                                      np.broadcast_to(geom[None], (N, S, K, 4))], -1))
        w = np.exp(-dk / 200)[None] * np.isfinite(ni)
        self.nbr_mean = nz((np.nan_to_num(ni) * w).sum(-1) / (w.sum(-1) + 0.05))
        sat = d["sat"]                                  # [N,S,2,16,16,16] float16; converted one init at a time
        self.sat = np.empty((N, S, 33, 16, 16), np.int8)  # 1/25 steps: small enough to publish
        for n in range(N):                              # per init: same values, a fraction of the peak memory
            x = sat[n].astype(np.float32)
            b13 = x[:, 0, 12:13]
            now_n = np.concatenate([x[:, 0, :6], (x[:, 0, 6:] - 270) / 30], 1)
            diff = x[:, 0] - x[:, 1]
            diff = np.concatenate([diff[:, :6] * 3, diff[:, 6:] / 8], 1)
            z = nz(np.concatenate([now_n, diff, np.isfinite(b13) * 1.0], 1))
            self.sat[n] = np.round(np.clip(z, -5, 5) * 25).astype(np.int8)
        del sat
        c = d["c3d"].astype(np.float32)                  # [N,S,2,4]
        self.c3d = nz(np.concatenate([c[:, :, 0] / 5, (c[:, :, 0] - c[:, :, 1]) / 2], -1))
        a = d["aero"].astype(np.float32)                 # [N,S,1+L,3]: AOD, dust AOD, PM2.5 (kg/m3)
        a = np.concatenate([np.log1p(a[..., :2] * 5), np.log1p(a[..., 2:] * 1e9 / 10)], -1)
        self.aero = nz(np.stack([np.concatenate([a[:, :, 0], a[:, :, li + 1], a[:, :, li + 1] - a[:, :, 0]], -1)
                                 for li in range(L)], 2))  # [N,S,L,9]
        st = d["static"].astype(np.float32)
        mu, sd = np.nanmean(st, 0), np.nanstd(st, 0) + 1e-6
        self.static = nz((st - mu) / sd)

    def index(self, split, seen_only=False, unseen_only=False):
        i, s, l = np.nonzero(np.isfinite(self.y) & (self.split == split)[:, None, None]
                             & np.isfinite(self.wn).all(-1))
        keep = np.ones(len(i), bool)
        if seen_only:
            keep = ~self.unseen[s]
        if unseen_only:
            keep = self.unseen[s]
        return np.stack([i[keep], s[keep], l[keep]], 1)


PACK = ("x", "own", "nbr", "sat", "c3d", "aero", "static", "wn", "y", "inno", "nbr_mean")


def save_inputs(D, path):
    t = D.split == "test"
    arrays = {k: getattr(D, k) if k == "static" else getattr(D, k)[t] for k in PACK}
    np.savez_compressed(path, split=D.split[t], init=D.init[t], unseen=D.unseen, region=D.region, nb=D.nb, **arrays)


class Net(nn.Module):
    def __init__(self, nx, variant):
        super().__init__()
        self.variant = variant
        self.cnn = nn.Sequential(nn.Conv2d(33, 16, 3, 2, 1), nn.GELU(), nn.Conv2d(16, 24, 3, 2, 1), nn.GELU(),
                                 nn.Conv2d(24, 24, 3, 2, 1), nn.GELU(), nn.Flatten(), nn.Linear(96, 16), nn.GELU())
        self.key = nn.Sequential(nn.Linear(7, 32), nn.GELU(), nn.Linear(32, 32))
        self.query = nn.Linear(nx, 32)
        n = nx + 8 + 1 + 32 + 16 + 33 + 8 + 9 + 10
        self.mlp = nn.Sequential(nn.Linear(n, 96), nn.GELU(), nn.Dropout(0.15), nn.Linear(96, 96), nn.GELU(),
                                 nn.Dropout(0.15), nn.Linear(96, 64), nn.GELU())
        self.out = nn.Linear(64, 7)
        nn.init.zeros_(self.out.weight)                  # start exactly at WeatherNext 3
        nn.init.zeros_(self.out.bias)

    def forward(self, x, own, flag, nbr, sat, c3d, aero, static, wn):
        v = self.variant
        flag = flag[:, None]
        own = own * flag
        if v == "noinnov":
            own, flag, nbr = own * 0, flag * 0, nbr * 0
        k = self.key(nbr)
        att = torch.softmax((k * self.query(x)[:, None]).sum(-1) / 5.6, 1)
        nb = (att[..., None] * k).sum(1)
        centre = sat[:, :, 7:9, 7:9].mean((2, 3))
        emb = self.cnn(sat)
        if v == "nonbr":
            nb = nb * 0
        if v == "nosat":
            emb, centre, c3d = emb * 0, centre * 0, c3d * 0
        if v == "noaero":
            aero = aero * 0
        if v == "nostatic":
            static = static * 0
        o = self.out(self.mlp(torch.cat([x, own, flag, nb, emb, centre, c3d, aero, static], 1)))
        p50 = wn[:, 2:3]
        q = p50 + o[:, :1] + (wn - p50) * torch.exp(o[:, 1:2].clamp(-1.5, 1.5)) + 0.3 * o[:, 2:]
        return q.sort(1).values


def batch(D, ix, flag):
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    t = lambda a: torch.from_numpy(np.ascontiguousarray(a))
    return (t(D.x[i, s, l]), t(D.own[i, s, l]), t(flag.astype(np.float32)), t(D.nbr[i, s]),
            t(D.sat[i, s].astype(np.float32) / 25), t(D.c3d[i, s]), t(D.aero[i, s, l]), t(D.static[s]), t(D.wn[i, s, l]))


def pinball(q, y):
    e = y[:, None] - q
    return torch.maximum(QT * e, (QT - 1) * e).mean(1)


def predict(net, D, ix, known):
    net.eval()
    with torch.no_grad():
        return np.concatenate([net(*batch(D, ix[j:j + 2048], np.full(len(ix[j:j + 2048]), known))).numpy()
                               for j in range(0, len(ix), 2048)])


def train(D, variant, seed, epochs=14):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    tr, va = D.index("train", seen_only=True), D.index("val", seen_only=True)
    yv = torch.from_numpy(D.y[va[:, 0], va[:, 1], va[:, 2]])
    net = Net(D.x.shape[-1], variant)
    opt = torch.optim.AdamW(net.parameters(), lr=2e-3, weight_decay=0.05)
    bs = 256
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 2e-3, total_steps=epochs * (len(tr) // bs), pct_start=0.15)
    best, state, hist = 1e9, None, []
    for ep in range(epochs):
        net.train()
        perm = rng.permutation(len(tr))
        for j in range(len(tr) // bs):
            ix = tr[perm[j * bs:(j + 1) * bs]]
            flag = (rng.random(bs) > 0.3).astype(np.float32)  # own-observation dropout: learn the unseen case
            loss = pinball(net(*batch(D, ix, flag)), torch.from_numpy(D.y[ix[:, 0], ix[:, 1], ix[:, 2]])).mean()
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 3)
            opt.step()
            sch.step()
        a = pinball(torch.from_numpy(predict(net, D, va, 1.0)), yv).mean().item()
        b = pinball(torch.from_numpy(predict(net, D, va, 0.0)), yv).mean().item()
        v = 0.75 * a + 0.25 * b
        hist.append([round(2 * a, 4), round(2 * b, 4)])
        if v < best:
            best, state = v, {k: p.clone() for k, p in net.state_dict().items()}
    net.load_state_dict(state)
    torch.save(state, f"{HERE}/weights/{variant}_{seed}.pt")
    return net, hist


# ---------------------------------------------------------------- evaluation
def crps(q, y):
    e = y[:, None] - q
    return 2 * np.maximum(np.array(QS) * e, (np.array(QS) - 1) * e).mean(1)


def linear_baseline(D, ix_tr, ix, known):
    """Least-squares shift of the WN3 quantiles from the latest errors (H6 opponent)."""
    def feats(ix):
        i, s = ix[:, 0], ix[:, 1]
        cols = [D.nbr_mean[i, s], np.ones(len(ix))]
        return np.stack(([D.inno[i, s]] if known else []) + cols, 1)

    out = D.wn[ix[:, 0], ix[:, 1], ix[:, 2]].copy()
    for l in range(len(LEADS)):
        a, b = ix_tr[ix_tr[:, 2] == l], ix[:, 2] == l
        res = D.y[a[:, 0], a[:, 1], l] - D.wn[a[:, 0], a[:, 1], l, 2]
        coef = np.linalg.lstsq(feats(a), res, rcond=None)[0]
        shift = feats(ix[b]) @ coef
        if known:
            r2 = res - feats(a) @ coef
            bias = np.zeros(S)
            for s in range(S):
                m = a[:, 1] == s
                bias[s] = r2[m].sum() / (m.sum() + 10)
            shift = shift + bias[ix[b, 1]]
        out[b] += shift[:, None].astype(np.float32)
    return out


def boot(diff, group, n=2000, seed=0):
    """95 % CI of the mean difference, resampling whole initialisation times."""
    g, inv = np.unique(group, return_inverse=True)
    s, c = np.bincount(inv, diff), np.bincount(inv)
    r = np.random.default_rng(seed).integers(0, len(g), (n, len(g)))
    return [float(v) for v in np.percentile(s[r].sum(1) / c[r].sum(1), [2.5, 97.5])]


def summarise(q, y):
    return dict(crps=float(crps(q, y).mean()), mae=float(np.abs(q[:, 2] - y).mean()),
                cover80=float(((y >= q[:, 0]) & (y <= q[:, 4])).mean()))


def evaluate(D, preds):
    res = {"n_inits": {s: int((D.split == s).sum()) for s in ("train", "val", "test")}, "tracks": {}}
    tr = D.index("train", seen_only=True)
    for track in ("known", "unseen"):
        ix = D.index("test", seen_only=track == "known", unseen_only=track == "unseen")
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        y = D.y[i, s, l]
        models = {"wn3": D.wn[i, s, l], "linear": linear_baseline(D, tr, ix, track == "known")}
        models.update(preds[track])
        c = {k: crps(v, y) for k, v in models.items()}
        out = {"n": int(len(y)), "groups": {}}
        groups = {"all": np.ones(len(y), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)},
                  "us": D.region[s] == "us", "asia": D.region[s] == "asia"}
        for gname, m in groups.items():
            g = {k: summarise(v[m], y[m]) for k, v in models.items()}
            for k in models:
                if k != "full":
                    g[k]["full_minus_this_ci"] = boot(c["full"][m] - c[k][m], i[m])
            g["n"] = int(m.sum())
            out["groups"][gname] = g
        res["tracks"][track] = out
    return res


def main():
    torch.set_num_threads(4)
    os.makedirs(f"{HERE}/weights", exist_ok=True)
    os.makedirs(f"{HERE}/results", exist_ok=True)
    D = Data()
    print("samples train", len(D.index("train", seen_only=True)), "val", len(D.index("val")), "test", len(D.index("test")))
    preds = {"known": {}, "unseen": {}}
    hist = {}
    for v in VARIANTS:
        acc = {"known": 0, "unseen": 0}
        for seed in SEEDS:
            t = time.time()
            net, hist[f"{v}_{seed}"] = train(D, v, seed)
            for track in acc:
                ix = D.index("test", seen_only=track == "known", unseen_only=track == "unseen")
                acc[track] = acc[track] + predict(net, D, ix, 1.0 if track == "known" else 0.0) / len(SEEDS)
            print(v, seed, "best val (known, unseen CRPS)", min(hist[f"{v}_{seed}"]), f"{time.time() - t:.0f}s", flush=True)
        for track in acc:
            preds[track][v] = acc[track]
    res = evaluate(D, preds)
    dump = {}
    tr = D.index("train", seen_only=True)
    for track in ("known", "unseen"):
        ix = D.index("test", seen_only=track == "known", unseen_only=track == "unseen")
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        dump.update({f"{track}_init": D.init[i], f"{track}_station": s, f"{track}_lead": np.array(LEADS)[l],
                     f"{track}_y": D.y[i, s, l], f"{track}_wn3": D.wn[i, s, l],
                     f"{track}_linear": linear_baseline(D, tr, ix, track == "known")})
        dump.update({f"{track}_{v}": preds[track][v].astype(np.float32) for v in VARIANTS})
    np.savez_compressed(f"{HERE}/results/test_predictions.npz", **dump)
    save_inputs(D, f"{HERE}/results/test_inputs.npz")
    res["history"] = hist
    json.dump(res, open(f"{HERE}/results/results.json", "w"), indent=1)
    for track, o in res["tracks"].items():
        for gname, g in o["groups"].items():
            print(track, gname, g["n"], {k: round(v["crps"], 3) for k, v in g.items() if k != "n"})


if __name__ == "__main__":
    main()
