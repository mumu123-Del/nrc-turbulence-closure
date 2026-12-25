"""OMNI-2 (PREREGISTRATION_2.md): station graph attention, raindrop-spectrum pretraining, causal online correction.

    python model2.py          run AFTER model.py (needs its committed test predictions and weights)
"""
import json
import os
import time

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

import model as M
from common import DATA, LEADS

HERE = os.path.dirname(os.path.abspath(__file__))
S = M.S
KN = 16


class SatEncoder(nn.Module):
    """Band attention (which spectral channels matter for this scene) followed by a small CNN."""

    def __init__(self):
        super().__init__()
        self.band = nn.Sequential(nn.Linear(33, 16), nn.GELU(), nn.Linear(16, 33))
        self.cnn = nn.Sequential(nn.Conv2d(33, 16, 3, 2, 1), nn.GELU(), nn.Conv2d(16, 24, 3, 2, 1), nn.GELU(),
                                 nn.Conv2d(24, 24, 3, 2, 1), nn.GELU(), nn.Flatten(), nn.Linear(96, 24), nn.GELU())

    def forward(self, sat):
        w = torch.sigmoid(self.band(sat.mean((2, 3))))
        sat = sat * (2 * w)[:, :, None, None]
        return torch.cat([self.cnn(sat), sat[:, :, 7:9, 7:9].mean((2, 3))], 1)  # 24 + 33


class Cross(nn.Module):
    def __init__(self, d, heads=4):
        super().__init__()
        self.h = heads
        self.q, self.k, self.v, self.o = (nn.Linear(d, d) for _ in range(4))
        self.bias = nn.Sequential(nn.Linear(5, 16), nn.GELU(), nn.Linear(16, heads))
        self.n1, self.n2, self.nk = nn.LayerNorm(d), nn.LayerNorm(d), nn.LayerNorm(d)
        self.ff = nn.Sequential(nn.Linear(d, 2 * d), nn.GELU(), nn.Dropout(0.15), nn.Linear(2 * d, d))

    def forward(self, q, kv, geom):
        B, K, d = kv.shape
        kv = self.nk(kv)
        a = self.q(self.n1(q)).view(B, self.h, 1, d // self.h)
        k = self.k(kv).view(B, K, self.h, d // self.h).transpose(1, 2)
        v = self.v(kv).view(B, K, self.h, d // self.h).transpose(1, 2)
        att = (a * k).sum(-1) / (d // self.h) ** 0.5 + self.bias(geom).transpose(1, 2)
        q = q + self.o((torch.softmax(att, -1)[..., None] * v).sum(2).reshape(B, d))
        return q + self.ff(self.n2(q))


class GraphNet(nn.Module):
    def __init__(self, nx, d=64):
        super().__init__()
        self.sat = SatEncoder()
        n = nx + 8 + 1 + 57 + 8 + 9 + 10
        self.query = nn.Sequential(nn.Linear(n, 128), nn.GELU(), nn.Dropout(0.15), nn.Linear(128, d))
        self.obs = nn.Sequential(nn.Linear(nx + 8 + 7 + 8, 96), nn.GELU(), nn.Linear(96, d))
        self.layers = nn.ModuleList([Cross(d), Cross(d)])
        self.head = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, 64), nn.GELU())
        self.out = nn.Linear(64, 7)
        nn.init.zeros_(self.out.weight)  # start exactly at WeatherNext 3
        nn.init.zeros_(self.out.bias)

    def forward(self, x, own, flag, sat, c3d, aero, static, wn, nx_, nown, nbr, nc3d):
        flag = flag[:, None]
        q = self.query(torch.cat([x, own * flag, flag, self.sat(sat), c3d, aero, static], 1))
        kv = self.obs(torch.cat([nx_, nown, nbr, nc3d], 2))
        geom = torch.cat([nbr[..., 2:3], nbr[..., 3:7]], 2)
        for layer in self.layers:
            q = layer(q, kv, geom)
        o = self.out(self.head(q))
        p50 = wn[:, 2:3]
        return (p50 + o[:, :1] + (wn - p50) * torch.exp(o[:, 1:2].clamp(-1.5, 1.5)) + 0.3 * o[:, 2:]).sort(1).values


def neighbours(D):
    """KN nearest SEEN stations, never the target itself; relative geometry and their t0 WN3 error."""
    ST = M.stations()
    lat = np.array([s["lat"] for s in ST])
    lon = np.array([s["lon"] for s in ST])
    elev = np.array([s["elev"] for s in ST], float)
    a, o = np.radians(lat), np.radians(lon)
    xyz = np.stack([np.cos(a) * np.cos(o), np.cos(a) * np.sin(o), np.sin(a)], 1) * 6371
    dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1))
    dist[:, D.unseen] = 1e9
    np.fill_diagonal(dist, 1e9)
    nb = np.argsort(dist, 1)[:, :KN]
    dk = np.take_along_axis(dist, nb, 1)
    assert not D.unseen[nb].any()
    geom = np.stack([dk / 300, (lat[nb] - lat[:, None]) / 3, (lon[nb] - lon[:, None]) / 3,
                     (elev[nb] - elev[:, None]) / 500], -1).astype(np.float32)
    return nb, dk.astype(np.float32), np.clip(geom, -5, 5)


def batch(D, G, ix, flag):
    nb, dk, geom = G
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    n = nb[s]
    ii, ll = i[:, None], l[:, None]
    t = lambda a: torch.from_numpy(np.ascontiguousarray(a))
    inno = D.own[ii, n, ll, 0]
    ok = D.own[ii, n, ll, 1]
    dist = np.minimum(dk[s], 3000) / 1000
    nbr = np.concatenate([np.stack([inno, ok, dist], -1), geom[s]], -1).astype(np.float32)
    return (t(D.x[i, s, l]), t(D.own[i, s, l]), t(flag.astype(np.float32)), t(D.sat[i, s].astype(np.float32) / 25),
            t(D.c3d[i, s]), t(D.aero[i, s, l]), t(D.static[s]), t(D.wn[i, s, l]),
            t(D.x[ii, n, ll]), t(D.own[ii, n, ll]), t(nbr), t(D.c3d[ii, n]))


def predict(net, D, G, ix, known):
    net.eval()
    with torch.no_grad():
        return np.concatenate([net(*batch(D, G, ix[j:j + 1024], np.full(len(ix[j:j + 1024]), known))).numpy()
                               for j in range(0, len(ix), 1024)])


# ------------------------------------------------------------ raindrop-spectrum pretraining
def pretrain_sat(seed=0, epochs=60):
    """GOES-18 patches at the Parsivel sites, 2024 only: rain / no rain, Dm, log10 Nw."""
    d = np.load(f"{DATA}/dsd.npz")
    x, y = d["train_x"].astype(np.float32), d["train_y"].astype(np.float32)
    x = x.reshape(-1, 16, 32, 32)
    y = y.reshape(-1, 3)
    keep = np.isfinite(y[:, 0]) & np.isfinite(x[:, 12]).mean((1, 2)).astype(bool)
    x, y = x[keep], y[keep]
    x = x.reshape(len(x), 16, 16, 2, 16, 2).mean((3, 5))
    z = np.concatenate([x[:, :6], (x[:, 6:] - 270) / 30], 1)
    z = np.concatenate([z, np.zeros_like(z), np.isfinite(x[:, 12:13])], 1)  # same 33 channels, no time difference
    z = torch.from_numpy(np.clip(np.nan_to_num(z), -5, 5).astype(np.float32))
    rain = torch.from_numpy((y[:, 0] > 0.1).astype(np.float32))
    reg = torch.from_numpy(np.stack([y[:, 1] - 1.2, (y[:, 2] - 3.5) / 0.6], 1))
    has = torch.isfinite(reg)
    reg = torch.nan_to_num(reg)
    torch.manual_seed(seed)
    enc, head = SatEncoder(), nn.Linear(57, 3)
    opt = torch.optim.AdamW([*enc.parameters(), *head.parameters()], lr=2e-3, weight_decay=0.05)
    for _ in range(epochs):
        for j in torch.randperm(len(z)).split(128):
            o = head(enc(z[j]))
            loss = F.binary_cross_entropy_with_logits(o[:, 0], rain[j])
            loss = loss + (F.smooth_l1_loss(o[:, 1:], reg[j], reduction="none") * has[j]).sum() / has[j].sum().clamp(1)
            opt.zero_grad()
            loss.backward()
            opt.step()
    print("pretrain: samples", len(z), "rain fraction", round(float(rain.mean()), 2), "loss", round(float(loss), 3), flush=True)
    return enc.state_dict()


def train(D, G, seed, pre=None, epochs=12):
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    tr, va = D.index("train", seen_only=True), D.index("val", seen_only=True)
    yv = torch.from_numpy(D.y[va[:, 0], va[:, 1], va[:, 2]])
    net = GraphNet(D.x.shape[-1])
    if pre is not None:
        net.sat.load_state_dict(pre)
    opt = torch.optim.AdamW(net.parameters(), lr=1.5e-3, weight_decay=0.08)
    bs = 256
    steps = len(tr) // bs
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 1.5e-3, total_steps=epochs * steps, pct_start=0.15)
    best, state = 1e9, None
    for _ in range(epochs):
        net.train()
        perm = rng.permutation(len(tr))
        for j in range(steps):
            ix = tr[perm[j * bs:(j + 1) * bs]]
            flag = (rng.random(bs) > 0.3).astype(np.float32)
            loss = M.pinball(net(*batch(D, G, ix, flag)), torch.from_numpy(D.y[ix[:, 0], ix[:, 1], ix[:, 2]])).mean()
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 3)
            opt.step()
            sch.step()
        a = M.pinball(torch.from_numpy(predict(net, D, G, va, 1.0)), yv).mean().item()
        b = M.pinball(torch.from_numpy(predict(net, D, G, va, 0.0)), yv).mean().item()
        v = 0.75 * a + 0.25 * b
        if v < best:
            best, state = v, {k: p.clone() for k, p in net.state_dict().items()}
    net.load_state_dict(state)
    return net, 2 * best


# ------------------------------------------------------------ causal online correction
def adapt(D, nb, ix, q, known, tau, kappa, alpha):
    """Shift quantiles by the recent error of this model, using only truths already observed at t0."""
    if alpha == 0:
        return q
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    N, L = len(D.init), len(LEADS)
    err = np.full((N, S, L), np.nan)
    err[i, s, l] = D.y[i, s, l] - q[:, 2]
    shift = np.zeros((N, S, L))
    for li, lead in enumerate(LEADS):
        for n in np.unique(i):
            past = np.nonzero(D.init + lead * 3600 <= D.init[n])[0]
            if not len(past):
                continue
            w = np.exp(-(D.init[n] - D.init[past]) / 86400 / tau)[:, None]
            e = err[past, :, li]
            ok = np.isfinite(e) * w
            total, count = np.nansum(e * w, 0), ok.sum(0)
            if not known:  # held-out stations: only the neighbouring seen stations' errors
                total, count = total[nb].mean(1), count[nb].mean(1)
            shift[n, :, li] = total / (count + kappa)
    return (q + alpha * shift[i, s, l][:, None]).astype(np.float32)


def v1_predict(D, ix, known):
    q = 0
    for seed in M.SEEDS:
        net = M.Net(D.x.shape[-1], "full")
        net.load_state_dict(torch.load(f"{HERE}/weights/full_{seed}.pt"))
        q = q + M.predict(net, D, ix, known) / len(M.SEEDS)
    return q


def main():
    torch.set_num_threads(4)
    D = M.Data()
    G = neighbours(D)
    TRACKS = (("known", 1.0), ("unseen", 0.0))
    index = {(sp, tr): D.index(sp, seen_only=tr == "known", unseen_only=tr == "unseen")
             for sp in ("val", "test") for tr, _ in TRACKS}
    pre = pretrain_sat()
    preds, val = {}, {}
    for name, p in (("graph", None), ("graph_dsd", pre)):
        preds[name] = {k: 0 for k in index}
        val[name] = []
        for seed in M.SEEDS:
            t = time.time()
            net, v = train(D, G, seed, p)
            val[name].append(v)
            torch.save(net.state_dict(), f"{HERE}/weights/{name}_{seed}.pt")
            for (sp, tr), ix in index.items():
                preds[name][sp, tr] = preds[name][sp, tr] + predict(net, D, G, ix, 1.0 if tr == "known" else 0.0) / len(M.SEEDS)
            print(name, seed, "val CRPS", round(v, 4), f"{time.time() - t:.0f}s", flush=True)
    star = min(val, key=lambda k: np.mean(val[k]))
    preds["v1"] = {(sp, tr): v1_predict(D, ix, 1.0 if tr == "known" else 0.0) for (sp, tr), ix in index.items()}
    preds["blend"] = {k: (preds["v1"][k] + preds[star][k]) / 2 for k in index}

    # choose the correction on validation only
    def val_score(params):
        out = 0
        for tr, w in (("known", 0.75), ("unseen", 0.25)):
            ix = index["val", tr]
            q = adapt(D, G[0], ix, preds["blend"]["val", tr], tr == "known", *params)
            out += w * M.crps(q, D.y[ix[:, 0], ix[:, 1], ix[:, 2]]).mean()
        return out

    grid = [(1, 1, 0)] + [(tau, kappa, a) for tau in (2, 5, 14) for kappa in (1, 4) for a in (0.25, 0.5, 0.75, 1.0)]
    best = min(grid, key=val_score)
    print("G* =", star, "correction (tau days, kappa, alpha) =", best, flush=True)

    res = {"selected": star, "correction": best, "val_crps": {k: float(np.mean(v)) for k, v in val.items()}, "tracks": {}}
    dump = {}
    for tr, _ in TRACKS:
        ix = index["test", tr]
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        y = D.y[i, s, l]
        models = {"wn3": D.wn[i, s, l], "v1": preds["v1"]["test", tr], "graph": preds["graph"]["test", tr],
                  "graph_dsd": preds["graph_dsd"]["test", tr], "blend": preds["blend"]["test", tr]}
        models["omni2"] = adapt(D, G[0], ix, models["blend"], tr == "known", *best)
        c = {k: M.crps(v, y) for k, v in models.items()}
        groups = {"all": np.ones(len(y), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)},
                  "us": D.region[s] == "us", "asia": D.region[s] == "asia"}
        out = {}
        for gname, m in groups.items():
            out[gname] = {k: M.summarise(v[m], y[m]) for k, v in models.items()}
            out[gname]["n"] = int(m.sum())
            out[gname]["ci"] = {
                "omni2_minus_v1": M.boot((c["omni2"] - c["v1"])[m], i[m]),
                "omni2_minus_wn3": M.boot((c["omni2"] - c["wn3"])[m], i[m]),
                "dsd_minus_graph": M.boot((c["graph_dsd"] - c["graph"])[m], i[m]),
                "correction_minus_blend": M.boot((c["omni2"] - c["blend"])[m], i[m])}
        res["tracks"][tr] = out
        dump.update({f"{tr}_{k}": v.astype(np.float32) for k, v in models.items()})
        dump.update({f"{tr}_y": y, f"{tr}_init": D.init[i], f"{tr}_station": s, f"{tr}_lead": np.array(LEADS)[l]})
    json.dump(res, open(f"{HERE}/results/results2.json", "w"), indent=1)
    np.savez_compressed(f"{HERE}/results/test_predictions2.npz", **dump)
    for tr, o in res["tracks"].items():
        for gname, g in o.items():
            print(tr, gname, g["n"], {k: round(v["crps"], 3) for k, v in g.items() if k not in ("n", "ci")})


if __name__ == "__main__":
    main()
