"""OMNI-3 (PREREGISTRATION_3.md): dense observation network + OI prior + flow-aligned station graph attention
+ multi-band satellite evolution, two-stage training, LightGBM blend, conformal shift.

    python model3.py          after build.py (and model.py, whose v1-full test predictions are used for P2)
"""
import json
import os
import time

import lightgbm as lgb
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

import model as M
from common import DATA, LEADS, QS, epoch, stations

HERE = os.path.dirname(os.path.abspath(__file__))
K, SEEDS, V = 32, (0, 1, 2), 10
QT = torch.tensor(QS)
nz = lambda a: np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)


def motion(sat):
    """sat [N,S,2,16,16,16] (now, -1 h).  Block matching on 10.3 um -> (N,S,3) motion, (N,S,L,4) upstream change."""
    now, old = sat[:, :, 0, 12].astype(np.float32), sat[:, :, 1, 12].astype(np.float32)
    N, S = now.shape[:2]
    best = np.full((N, S), np.inf, np.float32)
    vy, vx = np.zeros((N, S), int), np.zeros((N, S), int)
    shifts = [(a, b) for a in range(-V, V + 1) for b in range(-V, V + 1) if (16 - abs(a)) * (16 - abs(b)) >= 64]
    for a, b in sorted(shifts, key=lambda s: s[0] ** 2 + s[1] ** 2):
        d = (now[..., max(a, 0):16 + min(a, 0), max(b, 0):16 + min(b, 0)]
             - old[..., max(-a, 0):16 + min(-a, 0), max(-b, 0):16 + min(-b, 0)])
        d = d - d.mean((-1, -2), keepdims=True)
        e = (d * d).mean((-1, -2))
        m = e < best - 1e-3
        best[m], vy[m], vx[m] = e[m], a, b
    ok = np.isfinite(best)
    centre = now[..., 7:9, 7:9].mean((-1, -2))
    adv = np.zeros((N, S, len(LEADS), 4), np.float32)
    ii, ss = np.meshgrid(np.arange(N), np.arange(S), indexing="ij")
    for li, lead in enumerate(LEADS):
        r, c = np.round(7.5 - vy * lead).astype(int), np.round(7.5 - vx * lead).astype(int)
        inside = ok & (r >= 0) & (r < 16) & (c >= 0) & (c < 16)
        val = now[ii, ss, np.clip(r, 0, 15), np.clip(c, 0, 15)]
        adv[:, :, li, 0] = np.where(inside, np.nan_to_num(val - centre) / 10, 0)
        adv[:, :, li, 1] = inside
    speed = np.hypot(vy, vx) * ok
    adv[..., 2] = (speed / V)[:, :, None]
    adv[..., 3] = np.nan_to_num(np.sqrt(np.where(ok, best, 0)) / 10)[:, :, None]
    # image rows run north -> south, so the northward component is -vy
    mot = np.stack([-vy * ok / V, vx * ok / V, speed / V], -1).astype(np.float32)
    return mot, adv


class Dense:
    """Evaluation stations first (S0 of them), then auxiliary stations.  Everything uses information <= t0,
    except y."""

    def __init__(self, D, sparse=False):
        main = stations()
        S0 = len(main)
        aux = json.load(open(f"{HERE}/aux_stations.json"))
        ao = np.load(f"{DATA}/aux_obs.npz")
        o = np.load(f"{DATA}/obs.npz")
        assert int(ao["h0"]) == int(o["h0"])
        good = np.isfinite(ao["v"][..., 0]).mean(1) >= 0.5
        if sparse:
            good[:] = False
        aux = [a for a, g in zip(aux, good) if g]
        obs = np.concatenate([o["v"], ao["v"][good]], 0)
        st = main + aux
        S, L = len(st), len(LEADS)
        self.S0, self.S = S0, S
        self.unseen = np.array([s.get("unseen", False) for s in st])
        self.region = np.array([s["region"] for s in st])
        split, init = D.split, D.init
        self.split, self.init = split, init
        N = len(init)
        arr = {k: [] for k in ("t", "t_prev", "wind", "cloud")}
        for sp, e in zip(split, init):
            w = np.load(f"{DATA}/wn3/{sp}_{e}.npz")
            for k in arr:
                arr[k].append(np.concatenate([w[k], w[k + "_aux"][good]], 0))
        wn, prev = np.stack(arr["t"]).astype(np.float32), np.stack(arr["t_prev"]).astype(np.float32)
        wind, cloud = np.stack(arr["wind"]), np.stack(arr["cloud"])
        assert np.allclose(wn[:, :S0], D.wn, equal_nan=True)
        lat, lon = np.array([s["lat"] for s in st]), np.array([s["lon"] for s in st])
        elev = np.array([s["elev"] for s in st], float)
        hr = (init // 3600 - int(o["h0"])).astype(int)
        T = obs[..., 0]
        p50 = wn[..., 2]
        self.wn = wn
        self.y = np.stack([T[:, hr + l].T for l in LEADS], -1).astype(np.float32)
        now = T[:, hr].T
        inno = now - prev
        own = [np.stack([inno / 3, np.isfinite(inno) * 1.0, (now - p50[:, :, li]) / 8, (now - T[:, hr - 1].T) / 2,
                         (now - T[:, hr - 3].T) / 4, (T[:, hr + l - 24].T - p50[:, :, li]) / 5,
                         (now - obs[:, hr, 1].T) / 8, obs[:, hr, 2].T / 5], -1) for li, l in enumerate(LEADS)]
        self.own = nz(np.stack(own, 2))
        self.inno = nz(inno)
        vt = init[:, None] + np.array(LEADS) * 3600
        solar = (vt[:, None, :] / 3600 % 24 + lon[None, :, None] / 15) / 24 * 2 * np.pi
        doy = np.broadcast_to(((vt[:, None, :] / 86400) % 365.25) / 365.25 * 2 * np.pi, solar.shape)
        const = lambda v: np.broadcast_to(v[None, :, None], (N, S, L))
        lead_ix = np.broadcast_to(np.arange(L), (N, S, L))
        f = [np.sin(solar), np.cos(solar), np.sin(doy), np.cos(doy), const(lat / 45), const(np.cos(np.radians(lon))),
             const(np.sin(np.radians(lon))), const(elev / 1000), const((self.region == "asia") * 1.0),
             p50 / 20, wind / 5, cloud / 100]
        f += [(wn[..., i] - p50) / 2 for i in (0, 1, 3, 4)]
        f += [(prev[:, :, None] - p50) / 5]
        f += [(lead_ix == i) * 1.0 for i in range(L)]
        self.x = nz(np.stack(f, -1))

        # station graph: nearest KNOWN stations (evaluation-seen + auxiliary), never the target itself
        xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                        np.cos(np.radians(lat)) * np.sin(np.radians(lon)), np.sin(np.radians(lat))], 1) * 6371
        dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1))
        d2 = dist.copy()
        d2[:, self.unseen] = 1e9
        d2[d2 < 1.0] = 1e9
        self.nb = np.argsort(d2, 1)[:, :K]
        dk = np.take_along_axis(dist, self.nb, 1)
        self.dk = dk.astype(np.float32)
        ni = inno[:, self.nb]                                       # [N,S,K]
        ten = (now - T[:, hr - 3].T)[:, self.nb]
        contrast = prev[:, self.nb] - prev[:, :, None]
        wsp = obs[:, hr, 2].T[:, self.nb]
        g = lambda a: np.broadcast_to(a[None], (N, S, K))
        self.tok = nz(np.stack([ni / 3, np.isfinite(ni) * 1.0, g(dk / 200), g((lat[self.nb] - lat[:, None]) / 2),
                                g((lon[self.nb] - lon[:, None]) * np.cos(np.radians(lat))[:, None] / 2),
                                g((elev[self.nb] - elev[:, None]) / 500), ten / 4, contrast / 4, wsp / 5], -1)
                      ).astype(np.float16)

        # optimal interpolation of the neighbours' innovations; (length scale, noise) chosen on TRAIN only
        tr = split == "train"
        seen = ~self.unseen
        best = None
        for Ls in (80.0, 150.0, 300.0):
            for r in (0.3, 1.0):
                oi, var = self._oi(ni, dist, elev, Ls, r)
                m = np.isfinite(inno[tr][:, seen])
                mse = float((((oi[tr][:, seen] - np.nan_to_num(inno[tr][:, seen])) ** 2) * m).sum() / m.sum())
                if best is None or mse < best[0]:
                    best = (mse, Ls, r, oi, var)
        self.oi_param = dict(train_mse=best[0], length_km=best[1], noise=best[2])
        self.oi, self.oivar = best[3], best[4]

    def _oi(self, ni, dist, elev, Ls, r):
        nb = self.nb
        dz = np.abs(elev[nb][:, :, None] - elev[nb][:, None])
        B = np.exp(-dist[nb[:, :, None], nb[:, None]] / Ls - dz / 600)            # [S,K,K]
        b = np.exp(-self.dk / Ls - np.abs(elev[nb] - elev[:, None]) / 600)        # [S,K]
        oi, var = np.zeros(ni.shape[:2], np.float32), np.zeros(ni.shape[:2], np.float32)
        eye = np.eye(K)
        for i in range(len(ni)):
            ok = np.isfinite(ni[i])
            A = B * (ok[:, :, None] & ok[:, None]) + eye * np.where(ok, r, 1.0)[:, :, None]
            w = np.linalg.solve(A, (b * ok)[..., None])[..., 0]
            oi[i] = (w * np.nan_to_num(ni[i])).sum(1)
            var[i] = 1 - (w * b * ok).sum(1)
        return oi, var

    def index(self, split, who):
        """who: 'seen' / 'unseen' (evaluation stations) or 'pre' (evaluation-seen + auxiliary)."""
        ok = np.isfinite(self.y) & (self.split == split)[:, None, None] & np.isfinite(self.wn).all(-1)
        main = np.arange(self.S) < self.S0
        sel = {"seen": main & ~self.unseen, "unseen": main & self.unseen, "pre": ~self.unseen}[who]
        return np.stack(np.nonzero(ok & sel[None, :, None]), 1)


class Modal:
    """Satellite / aerosol / static modalities: evaluation stations only; auxiliary rows are zeros + flag 0."""

    def __init__(self, D, variant="full"):
        self.S0 = M.S
        sat = np.load(f"{DATA}/ds.npz")["sat"]
        self.mot, self.adv = motion(sat)
        del sat
        self.sat, self.c3d, self.aero, self.static = D.sat, D.c3d, D.aero, D.static
        self.drop(variant)

    def drop(self, variant):
        self.variant = variant
        return self


def batch(G, Md, ix, flag):
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    t = lambda a: torch.from_numpy(np.ascontiguousarray(a, dtype=np.float32))
    has = s < Md.S0
    sm = np.where(has, s, 0)
    B = len(ix)
    v = Md.variant
    mot = Md.mot[i, sm] * has[:, None]
    adv = Md.adv[i, sm, l] * has[:, None]
    c3d = Md.c3d[i, sm] * has[:, None]
    aero = Md.aero[i, sm, l] * has[:, None]
    static = Md.static[sm] * has[:, None]
    rows = np.nonzero(has)[0]
    sat = Md.sat[i[rows], s[rows]].astype(np.float32) / 25
    if v == "nosat":
        mot, adv, c3d, sat = mot * 0, adv * 0, c3d * 0, sat * 0
    if v == "noaero":
        aero = aero * 0
    if v == "nostatic":
        static = static * 0
    tok = G.tok[i, s].astype(np.float32)
    # flow alignment: how far upstream (+) / downstream (-) each neighbour lies relative to the cloud motion
    nrm = np.maximum(np.hypot(mot[:, 0], mot[:, 1]), 1e-6)[:, None]
    along = -(tok[:, :, 3] * mot[:, 0:1] + tok[:, :, 4] * mot[:, 1:2]) / nrm
    cross = (tok[:, :, 4] * mot[:, 0:1] - tok[:, :, 3] * mot[:, 1:2]) / nrm
    tok = np.concatenate([tok, along[..., None], np.abs(cross)[..., None], np.broadcast_to(mot[:, None], (B, K, 3))], -1)
    f = flag.astype(np.float32)[:, None]
    inno = G.inno[i, s][:, None] * f
    oi = G.oi[i, s][:, None]
    q = np.concatenate([G.x[i, s, l], G.own[i, s, l] * f, f, oi / 3, G.oivar[i, s][:, None], mot, adv,
                        has[:, None]], 1)
    return dict(q=t(q), tok=t(tok), d=t(G.dk[s]), sat=t(sat), rows=torch.from_numpy(rows), c3d=t(c3d), aero=t(aero),
                static=t(static), inno=t(inno), oi=t(oi), wn=t(G.wn[i, s, l]))


class Cross(nn.Module):
    def __init__(self, d, heads=4):
        super().__init__()
        self.h = heads
        self.q, self.kv, self.o = nn.Linear(d, d), nn.Linear(d, 2 * d), nn.Linear(d, d)
        self.decay = nn.Parameter(torch.linspace(0.2, 2.0, heads))   # per-head distance decay (units of 200 km)
        self.n1 = nn.LayerNorm(d)
        self.ff = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, 2 * d), nn.GELU(), nn.Linear(2 * d, d))

    def forward(self, q, tok, dist):
        B, n, d = tok.shape
        h = self.h
        Q = self.q(self.n1(q)).view(B, h, 1, d // h)
        k, v = self.kv(tok).view(B, n, 2, h, d // h).permute(2, 0, 3, 1, 4)
        a = (Q * k).sum(-1) / (d // h) ** 0.5 - F.softplus(self.decay)[None, :, None] * dist[:, None] / 200
        o = (torch.softmax(a, -1)[..., None] * v).sum(2).reshape(B, d)
        q = q + self.o(o)
        return q + self.ff(q)


class Net(nn.Module):
    def __init__(self, nq, ntok, ns, d=48):
        super().__init__()
        self.query = nn.Sequential(nn.Linear(nq, d), nn.GELU(), nn.Linear(d, d))
        self.token = nn.Sequential(nn.Linear(ntok, d), nn.GELU(), nn.Linear(d, d))
        self.att = nn.ModuleList([Cross(d), Cross(d)])
        self.band = nn.Sequential(nn.Linear(33, 16), nn.GELU(), nn.Linear(16, 33))
        self.cnn = nn.Sequential(nn.Conv2d(33, 16, 3, 2, 1), nn.GELU(), nn.Conv2d(16, 24, 3, 2, 1), nn.GELU(),
                                 nn.Conv2d(24, 24, 3, 2, 1), nn.GELU(), nn.Flatten(), nn.Linear(96, 16), nn.GELU())
        self.centre = nn.Sequential(nn.Linear(33, 16), nn.GELU())
        self.mm = nn.Sequential(nn.Linear(32 + 8 + 9 + ns, 32), nn.GELU(), nn.Dropout(0.3))
        self.mlp = nn.Sequential(nn.Linear(nq + d + 32, 128), nn.GELU(), nn.Dropout(0.1), nn.Linear(128, 96), nn.GELU(),
                                 nn.Dropout(0.1), nn.Linear(96, 64), nn.GELU())
        self.out = nn.Linear(64, 9)
        nn.init.zeros_(self.out.weight)      # start exactly at WeatherNext 3
        nn.init.zeros_(self.out.bias)

    def forward(self, b):
        q = self.query(b["q"])
        tok = self.token(b["tok"])
        for a in self.att:
            q = a(q, tok, b["d"])
        B = len(q)
        emb = torch.zeros(B, 32)
        if len(b["rows"]):
            s = b["sat"]
            s = s * (2 * torch.sigmoid(self.band(s.mean((2, 3)))))[:, :, None, None]
            emb = emb.index_copy(0, b["rows"], torch.cat([self.cnn(s), self.centre(s[:, :, 7:9, 7:9].mean((2, 3)))], 1))
        mm = self.mm(torch.cat([emb, b["c3d"], b["aero"], b["static"]], 1))
        o = self.out(self.mlp(torch.cat([b["q"], q, mm], 1)))
        wn = b["wn"]
        p50 = wn[:, 2:3]
        gain = o[:, 7:8] * b["inno"] + o[:, 8:9] * b["oi"]          # learned, state-dependent assimilation gain
        out = p50 + gain + o[:, :1] + (wn - p50) * torch.exp(o[:, 1:2].clamp(-1.5, 1.5)) + 0.3 * o[:, 2:7]
        return out.sort(1).values


def pinball(q, y):
    e = y[:, None] - q
    return torch.maximum(QT * e, (QT - 1) * e).mean(1)


def predict(net, G, Md, ix, known):
    net.eval()
    with torch.no_grad():
        return np.concatenate([net(batch(G, Md, ix[j:j + 1024], np.full(len(ix[j:j + 1024]), known))).numpy()
                               for j in range(0, len(ix), 1024)])


def fit_or_load(path, net, *args):
    if os.environ.get("OMNI3_RESUME") and os.path.exists(path):
        net.load_state_dict(torch.load(path))
        return None, "loaded"
    out = fit(net, *args)
    torch.save(net.state_dict(), path)
    return out


def fit(net, G, Md, tr, seed, epochs, bs, lr, tag):
    rng = np.random.default_rng(seed)
    va = G.index("val", "seen")                       # labels of held-out stations are never used
    yv = torch.from_numpy(G.y[va[:, 0], va[:, 1], va[:, 2]])
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=0.05)
    steps = len(tr) // bs
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, lr, total_steps=epochs * steps, pct_start=0.15)

    def score():
        a = pinball(torch.from_numpy(predict(net, G, Md, va, 1.0)), yv).mean().item()
        b = pinball(torch.from_numpy(predict(net, G, Md, va, 0.0)), yv).mean().item()
        return 2 * (0.75 * a + 0.25 * b)

    best, state, hist = score(), {k: p.clone() for k, p in net.state_dict().items()}, []
    for ep in range(epochs):
        net.train()
        t0 = time.time()
        perm = rng.permutation(len(tr))
        for j in range(steps):
            ix = tr[perm[j * bs:(j + 1) * bs]]
            flag = (rng.random(bs) > 0.3).astype(np.float32)
            y = torch.from_numpy(G.y[ix[:, 0], ix[:, 1], ix[:, 2]])
            loss = pinball(net(batch(G, Md, ix, flag)), y).mean()
            opt.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 3)
            opt.step()
            sch.step()
        v = score()
        hist.append(round(v, 4))
        print(tag, "epoch", ep, "val", round(v, 4), f"{time.time() - t0:.0f}s", flush=True)
        if v < best:
            best, state = v, {k: p.clone() for k, p in net.state_dict().items()}
    net.load_state_dict(state)
    return best, hist


def make_net(G, Md):
    b = batch(G, Md, G.index("val", "seen")[:4], np.ones(4))
    return Net(b["q"].shape[1], b["tok"].shape[2], b["static"].shape[1])


def dsd_pretrain(net, seed):
    """Teach the satellite encoder raindrop spectra (rain yes/no, Dm, log10 Nw) on the 2024 disdrometer pairs."""
    d = np.load(f"{DATA}/dsd.npz")
    x, y = d["train_x"].astype(np.float32), d["train_y"].astype(np.float32)
    x = x.reshape(-1, 16, 16, 2, 16, 2).mean((3, 5))
    y = y.reshape(-1, 3)
    ok = np.isfinite(x[:, 12]).all((1, 2)) & np.isfinite(y[:, 0])
    x, y = x[ok], y[ok]
    now = np.concatenate([x[:, :6], (x[:, 6:] - 270) / 30], 1)
    z = nz(np.concatenate([now, np.zeros_like(now), np.ones_like(now[:, :1])], 1))
    z = torch.from_numpy(np.clip(z, -5, 5))
    rain = torch.from_numpy((y[:, 0] > 0.1).astype(np.float32))
    reg = torch.from_numpy(np.nan_to_num((y[:, 1:] - np.nanmean(y[:, 1:], 0)) / np.nanstd(y[:, 1:], 0)))
    has = torch.from_numpy(np.isfinite(y[:, 1:]).astype(np.float32))
    torch.manual_seed(seed)
    head = nn.Linear(32, 3)
    mods = [net.band, net.cnn, net.centre, head]
    opt = torch.optim.AdamW([p for m in mods for p in m.parameters()], lr=3e-3, weight_decay=0.05)
    rng = np.random.default_rng(seed)
    for step in range(400):
        ix = torch.from_numpy(rng.integers(0, len(z), 128))
        a = z[ix]
        if step % 2:
            a = a.flip(-1)
        a = a * (2 * torch.sigmoid(net.band(a.mean((2, 3)))))[:, :, None, None]
        o = head(torch.cat([net.cnn(a), net.centre(a[:, :, 7:9, 7:9].mean((2, 3)))], 1))
        loss = F.binary_cross_entropy_with_logits(o[:, 0], rain[ix])
        loss = loss + 0.5 * (F.smooth_l1_loss(o[:, 1:], reg[ix], reduction="none") * has[ix]).sum() / (has[ix].sum() + 1)
        opt.zero_grad()
        loss.backward()
        opt.step()
    print("dsd pretrain", seed, "n", len(z), "loss", round(loss.item(), 3), flush=True)


def make_net_from(G, Md, ix):
    b = batch(G, Md, ix[:4], np.ones(4))
    return Net(b["q"].shape[1], b["tok"].shape[2], b["static"].shape[1]).eval()


def table(G, Md, ix, flag):
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    f = flag.astype(np.float32)[:, None]
    has = (s < Md.S0)[:, None].astype(np.float32)
    sm = np.where(s < Md.S0, s, 0)
    if getattr(Md, "satsum", None) is None:  # patch summaries once per (init, station), not once per sample
        Md.satsum = np.stack([np.concatenate([a[..., 7:9, 7:9].mean((-1, -2), dtype=np.float32),
                                              a.mean((-1, -2), dtype=np.float32)], -1) for a in Md.sat]) / 25
    tok = G.tok[i, s].astype(np.float32)
    return np.concatenate([
        G.x[i, s, l], G.own[i, s, l] * f, f, G.oi[i, s][:, None], G.oivar[i, s][:, None],
        tok[:, :6, [0, 2, 5, 7]].reshape(len(ix), -1), tok[:, :, 0].mean(1, keepdims=True),
        tok[:, :, 0].std(1, keepdims=True), Md.mot[i, sm] * has, Md.adv[i, sm, l] * has,
        Md.satsum[i, sm] * has, Md.c3d[i, sm] * has, Md.aero[i, sm, l] * has,
        Md.static[sm] * has, has], 1).astype(np.float32)


def gbm(G, Md):
    rng = np.random.default_rng(0)
    seen, pre = G.index("train", "seen"), G.index("train", "pre")
    auxix = pre[pre[:, 1] >= G.S0]
    auxix = auxix[rng.permutation(len(auxix))[:150000]]
    tr = np.concatenate([seen, seen, auxix])
    flag = np.concatenate([np.ones(len(seen)), np.zeros(len(seen)), (rng.random(len(auxix)) > 0.3) * 1.0])
    va = G.index("val", "seen")
    res = lambda ix: G.y[ix[:, 0], ix[:, 1], ix[:, 2]] - G.wn[ix[:, 0], ix[:, 1], ix[:, 2], 2]
    Xa, ya = table(G, Md, tr, flag), res(tr)
    Xv = np.concatenate([table(G, Md, va, np.ones(len(va))), table(G, Md, va, np.zeros(len(va)))])
    yv = np.concatenate([res(va), res(va)])
    models = []
    dtr = lgb.Dataset(Xa, ya, free_raw_data=False)
    for q in QS:
        t0 = time.time()
        p = dict(objective="quantile", alpha=q, learning_rate=0.04, num_leaves=47, min_data_in_leaf=300,
                 feature_fraction=0.7, bagging_fraction=0.6, bagging_freq=1, lambda_l2=5.0, num_threads=4,
                 verbosity=-1, seed=0)
        m = lgb.train(p, dtr, 900, valid_sets=[lgb.Dataset(Xv, yv, reference=dtr)],
                      callbacks=[lgb.early_stopping(60, verbose=False)])
        os.makedirs(f"{HERE}/weights", exist_ok=True)
        m.save_model(f"{HERE}/weights/omni3_gbm_{int(q * 100)}.txt", num_iteration=m.best_iteration)
        models.append(m)
        print("gbm", q, "iters", m.best_iteration, f"{time.time() - t0:.0f}s", flush=True)
    return models


def gbm_predict(models, G, Md, ix, flag):
    X = table(G, Md, ix, np.full(len(ix), flag))
    q = np.stack([m.predict(X, num_iteration=m.best_iteration) for m in models], 1)
    return np.sort(q + G.wn[ix[:, 0], ix[:, 1], ix[:, 2], 2:3], 1).astype(np.float32)


def linear_dense(G, ix_tr, ix, known):
    """Classical data assimilation baseline: least squares on own innovation, dense OI increment and station bias."""
    def feats(a):
        i, s = a[:, 0], a[:, 1]
        cols = [G.oi[i, s], np.ones(len(a))]
        return np.stack(([G.inno[i, s]] if known else []) + cols, 1)

    out = G.wn[ix[:, 0], ix[:, 1], ix[:, 2]].copy()
    for l in range(len(LEADS)):
        a, b = ix_tr[ix_tr[:, 2] == l], ix[:, 2] == l
        res = G.y[a[:, 0], a[:, 1], l] - G.wn[a[:, 0], a[:, 1], l, 2]
        coef = np.linalg.lstsq(feats(a), res, rcond=None)[0]
        shift = feats(ix[b]) @ coef
        if known:
            r2 = res - feats(a) @ coef
            bias = np.bincount(a[:, 1], r2, G.S) / (np.bincount(a[:, 1], minlength=G.S) + 10)
            shift = shift + bias[ix[b, 1]]
        out[b] += shift[:, None].astype(np.float32)
    return out


GKEYS, MKEYS = ("x", "own", "inno", "oi", "oivar", "tok", "wn", "y"), ("mot", "adv", "c3d", "aero", "sat")


def save_bundle(D, G, Md):
    """Everything needed to re-run inference on the test period (evaluation stations only)."""
    t = D.split == "test"
    out = {k: getattr(G, k)[t][:, :G.S0] for k in GKEYS}
    out.update({"m_" + k: getattr(Md, k)[t] for k in MKEYS})
    np.savez_compressed(f"{HERE}/results/omni3_test_inputs.npz", static=Md.static, dk=G.dk[:G.S0],
                        unseen=G.unseen[:G.S0], init=D.init[t], **out)


def main():
    torch.set_num_threads(4)
    os.makedirs(f"{HERE}/weights", exist_ok=True)
    os.makedirs(f"{HERE}/results", exist_ok=True)
    D = M.Data()
    G = Dense(D)
    Md = Modal(D)
    print("stations", G.S0, "+ aux", G.S - G.S0, "OI", G.oi_param, "samples pre", len(G.index("train", "pre")),
          "train", len(G.index("train", "seen")), "val", len(G.index("val", "seen")), flush=True)
    FLAG = {"known": 1.0, "unseen": 0.0}
    WHO = {"known": "seen", "unseen": "unseen"}
    test = {t: G.index("test", w) for t, w in WHO.items()}
    va = G.index("val", "seen")
    yva = G.y[va[:, 0], va[:, 1], va[:, 2]]
    preds = {t: {} for t in FLAG}
    acc = {}
    val_full = {}
    hist = {}
    pre = G.index("train", "pre")
    for seed in SEEDS:
        torch.manual_seed(seed)
        Md.drop("full")
        net = make_net(G, Md)
        _, hist[f"pre_{seed}"] = fit_or_load(f"{HERE}/weights/omni3_pre_{seed}.pt", net, G, Md, pre, seed, 5, 512,
                                              2.5e-3, f"pretrain{seed}")
        base = {k: p.clone() for k, p in net.state_dict().items()}
        for v in ("full", "dsd", "nosat", "noaero", "nostatic"):
            torch.manual_seed(100 + seed)
            net.load_state_dict(base)
            path = f"{HERE}/weights/omni3_{v}_{seed}.pt"
            if v == "dsd":
                dsd_pretrain(net, seed)
                torch.manual_seed(100 + seed)
            Md.drop(v)
            _, hist[f"{v}_{seed}"] = fit_or_load(path, net, G, Md, G.index("train", "seen"), seed, 6, 256, 6e-4,
                                                 f"{v}{seed}")
            for t, f in FLAG.items():
                acc[v, t] = acc.get((v, t), 0) + predict(net, G, Md, test[t], f) / len(SEEDS)
                if v in ("full", "dsd"):
                    val_full[v, t] = val_full.get((v, t), 0) + predict(net, G, Md, va, f) / len(SEEDS)
    for (v, t), a in acc.items():
        preds[t][f"net_{v}"] = a
    vscore = {v: float(sum(c * M.crps(val_full[v, t], yva).mean() for t, c in (("known", 0.75), ("unseen", 0.25))))
              for v in ("full", "dsd")}
    chosen = min(vscore, key=vscore.get)
    print("validation", vscore, "-> main network:", chosen, flush=True)
    val_full = {t: val_full[chosen, t] for t in FLAG}
    for t in FLAG:
        preds[t]["net"] = preds[t][f"net_{chosen}"]

    # sparse ablation: only the 217 stations, no pretraining (same number of fine-tune + pretrain passes)
    Gs = Dense(D, sparse=True)
    Md.drop("full")
    a = {t: 0 for t in FLAG}
    for seed in SEEDS:
        torch.manual_seed(seed)
        net = make_net(Gs, Md)
        _, hist[f"sparse_{seed}"] = fit_or_load(f"{HERE}/weights/omni3_sparse_{seed}.pt", net, Gs, Md,
                                                 Gs.index("train", "seen"), seed, 14, 256, 2e-3, f"sparse{seed}")
        for t, f in FLAG.items():
            ix = Gs.index("test", WHO[t])
            assert np.array_equal(ix, test[t])
            a[t] = a[t] + predict(net, Gs, Md, ix, f) / len(SEEDS)
    for t in FLAG:
        preds[t]["net_sparse"] = a[t]

    models = gbm(G, Md)
    val_gbm = {t: gbm_predict(models, G, Md, va, f) for t, f in FLAG.items()}
    for t, f in FLAG.items():
        preds[t]["gbm"] = gbm_predict(models, G, Md, test[t], f)
    score = lambda w: sum(c * M.crps((1 - w) * val_full[t] + w * val_gbm[t], yva).mean()
                          for t, c in (("known", 0.75), ("unseen", 0.25)))
    w = float(min(np.linspace(0, 1, 21), key=score))
    shifts = {}
    for t in FLAG:
        blend = (1 - w) * val_full[t] + w * val_gbm[t]
        sh = np.stack([[np.quantile(yva[va[:, 2] == li] - blend[va[:, 2] == li, k], q) for k, q in enumerate(QS)]
                       for li in range(len(LEADS))]).astype(np.float32)
        b = (1 - w) * preds[t]["net"] + w * preds[t]["gbm"]
        preds[t]["omni3_nocal"] = b.astype(np.float32)
        preds[t]["omni3"] = np.sort(b + sh[test[t][:, 2]], 1).astype(np.float32)
        shifts[t] = sh.round(3).tolist()

    v1 = np.load(f"{HERE}/results/test_predictions.npz")
    tr_seen = G.index("train", "seen")
    res = dict(n_inits={s: int((D.split == s).sum()) for s in ("train", "val", "test")}, aux_stations=G.S - G.S0,
               oi=G.oi_param, blend_weight_gbm=w, val_score=vscore, main_variant=chosen, conformal_shift=shifts, history=hist, tracks={})
    dump = {}
    for t in FLAG:
        ix = test[t]
        i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
        y = G.y[i, s, l]
        assert np.array_equal(v1[f"{t}_station"], s) and np.allclose(v1[f"{t}_y"], y)
        mods = dict(wn3=G.wn[i, s, l], linear_sparse=v1[f"{t}_linear"],
                    linear_dense=linear_dense(G, tr_seen, ix, t == "known"), v1=v1[f"{t}_full"], **preds[t])
        c = {k: M.crps(v, y) for k, v in mods.items()}
        groups = {"all": np.ones(len(y), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)},
                  "us": G.region[s] == "us", "asia": G.region[s] == "asia"}
        pairs = [("omni3", "wn3"), ("omni3", "v1"), ("omni3", "linear_dense"), ("omni3", "omni3_nocal"),
                 ("net_full", "net_sparse"), ("net_full", "net_nosat"), ("net_full", "net_noaero"),
                 ("net_full", "net_nostatic"), ("net_dsd", "net_full"),
                 ("net", "gbm")]
        out = {}
        for g, m in groups.items():
            out[g] = {k: M.summarise(v[m], y[m]) for k, v in mods.items()}
            out[g]["n"] = int(m.sum())
            out[g]["diff_ci"] = {f"{a}-{b}": [float((c[a][m] - c[b][m]).mean())] + M.boot(c[a][m] - c[b][m], i[m])
                                 for a, b in pairs}
        res["tracks"][t] = out
        dump.update({f"{t}_{k}": v.astype(np.float32) for k, v in mods.items()})
        dump.update({f"{t}_y": y, f"{t}_station": s, f"{t}_lead": np.array(LEADS)[l], f"{t}_init": D.init[i]})
        for g, o in out.items():
            print(t, g, o["n"], {k: round(v["crps"], 3) for k, v in o.items() if k not in ("n", "diff_ci")}, flush=True)
        print(t, "diffs", {k: [round(x, 3) for x in v] for k, v in out["all"]["diff_ci"].items()})
    np.savez_compressed(f"{HERE}/results/omni3_predictions.npz", **dump)
    save_bundle(D, G, Md)
    json.dump(res, open(f"{HERE}/results/results3.json", "w"), indent=1)


if __name__ == "__main__":
    main()
