"""OCEQ: Observation-Conditioned, rank-preserving Ensemble Query head.

A continuous station decoder on top of an existing ensemble forecast that, unlike
the WeatherNext 3 station head, also *takes recent station observations as input*
(from neighbouring stations, never from the queried station unless stated).

    python -m wsr.st_model --data /tmp/st/stations.npz --out results

Parts
  1. physics prior         lapse-rate correction for the station/model height difference
  2. observation attention k nearest reporting stations, attention over their latest
                           innovation (obs - analysis) and 14-day same-hour bias
  3. rank-preserving head  member' = mean + shift + scale*(member - mean) + tau*q[rank]
                           monotone in the raw member, so the raw ensemble's rank
                           structure (spatial / temporal dependence) is kept
  4. objective             fair CRPS
"""
import argparse
import json
import os
import time

import numpy as np
import torch
from torch import nn

LAPSE = 0.0065
K = 8  # neighbours
HISTORY = 14  # days of same-hour observation-minus-analysis
NT = 1460
T_VAL, T_TEST = 243 * 4, 273 * 4  # 1 Sep and 1 Oct 2022, in 6 h steps


def unit_vectors(lat, lon):
    a, o = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(a) * np.cos(o), np.cos(a) * np.sin(o), np.sin(a)], 1)


class Data:
    def __init__(self, path, heldout_region=None, split_seed=0, refresh=0):
        """refresh: hours after init at which the head is (re)run with the observations
        available then; the forecast itself is not rerun.  Only leads > refresh exist."""
        self.refresh = refresh
        z = np.load(path)
        self.lat, self.lon = z["lat"].astype(np.float32), z["lon"].astype(np.float32)
        self.elev, self.orog, self.lsm = [z[k].astype(np.float32) for k in ("elev", "orog", "lsm")]
        self.ids = z["ids"]
        obs, ana = z["obs"].astype(np.float32), z["ana"].astype(np.float32)
        fc, self.inits, self.leads = z["fc"].astype(np.float32), z["inits"], z["leads"]
        S = self.S = len(self.lat)

        # Unsupervised gross-error check, identical for every method: an observation
        # more than 20 K away from the analysis (height corrected) is dropped.
        innov = obs - (ana - LAPSE * (self.elev - self.orog))
        bad = np.abs(innov) > 20
        obs[bad] = np.nan
        self.rejected = float(bad.sum() / np.isfinite(z["obs"]).sum())
        self.obs = obs
        diff = obs - ana  # NaN where no report

        dz = self.elev - self.orog
        self.fc = fc - (LAPSE * dz)[None, None, None]  # [N, L, M, S], lapse adjusted
        self.fc_raw_offset = (LAPSE * dz).astype(np.float32)
        N, L = len(self.inits), len(self.leads)

        r = refresh // 6
        d0 = diff[self.inits + r]  # latest innovation, known at issue time (init + refresh)
        bias = np.full((N, L, S), np.nan, np.float32)
        for k, lead in enumerate(self.leads):
            step = int(lead) // 6
            first = max(1, int(np.ceil((lead - refresh) / 24)))  # valid - 4*D <= issue time
            for n, t0 in enumerate(self.inits):
                times = [t0 + step - 4 * D for D in range(first, first + HISTORY)]
                times = [t for t in times if t >= 0]
                assert all(t <= t0 + r for t in times)
                if times:
                    x = diff[times]
                    c = np.isfinite(x).sum(0)
                    bias[n, k] = np.where(c >= 3, np.nansum(x, 0) / np.maximum(c, 1), np.nan)
        self.d0, self.bias = d0, bias

        # station split
        rng = np.random.default_rng(split_seed)
        unseen = rng.random(S) < 0.2
        if heldout_region:
            la0, la1, lo0, lo1 = heldout_region
            lon = (self.lon + 180) % 360 - 180
            unseen = (self.lat >= la0) & (self.lat <= la1) & (lon >= lo0) & (lon <= lo1)
        self.unseen = unseen
        self.train_st = np.flatnonzero(~unseen)

        # K nearest *training* stations of every station (never itself, never an unseen one)
        u = unit_vectors(self.lat, self.lon).astype(np.float32)
        pool = torch.tensor(u[self.train_st])
        nbr = np.empty((S, K), np.int64)
        dist = np.empty((S, K), np.float32)
        for i in range(0, S, 512):
            sim = torch.tensor(u[i:i + 512]) @ pool.T
            top = sim.topk(K + 4, 1).indices.numpy()
            for r, row in enumerate(top):
                s = i + r
                cand = self.train_st[row]
                km = 6371 * np.linalg.norm(u[cand] - u[s], axis=1)
                # drop the station itself and co-located duplicates (< 2 km)
                sel = np.flatnonzero((cand != s) & (km > 2))[:K]
                nbr[s], dist[s] = cand[sel], km[sel]
        self.nbr, self.dist = nbr, dist

        t = torch.from_numpy
        self.T = {
            "fc": t(self.fc), "d0": t(d0), "bias": t(bias), "nbr": t(nbr), "dist": t(dist),
            "elev": t(self.elev), "orog": t(self.orog), "lsm": t(self.lsm),
            "lat": t(self.lat), "lon": t(self.lon), "obs": t(obs), "ana": t(ana),
        }
        self.fmean = self.T["fc"].mean(2)
        self.fsd = self.T["fc"].std(2)

    def samples(self, split, stations):
        """Indices (n, k, s) with a valid observation; splits are separated in time."""
        out = []
        for n, t0 in enumerate(self.inits):
            for k, lead in enumerate(self.leads):
                v = t0 + int(lead) // 6
                if lead <= self.refresh:
                    continue
                if split == "train" and not (v < T_VAL and t0 >= 4 * 15):
                    continue
                if split == "val" and not (t0 >= T_VAL and v < T_TEST):
                    continue
                if split == "test" and not (t0 >= T_TEST and v < NT):
                    continue
                s = stations[np.isfinite(self.obs[v, stations])]
                out.append(np.stack([np.full(len(s), n), np.full(len(s), k), s], 1))
        return torch.from_numpy(np.concatenate(out))


def features(D, idx, use_nbr, use_own):
    T = D.T
    n, k, s = idx.unbind(1)
    t0 = torch.from_numpy(D.inits)[n]
    lead = torch.from_numpy(D.leads)[k]
    v = t0 + lead // 6
    lat, lon = T["lat"][s] * (np.pi / 180), T["lon"][s] * (np.pi / 180)
    solar = (v % 4) * (np.pi / 2) + lon
    doy = v.float() / NT * 2 * np.pi
    m, sd = D.fmean[n, k, s], D.fsd[n, k, s]
    ana0 = T["ana"][t0, s] - LAPSE * (T["elev"][s] - T["orog"][s])
    base = torch.stack([
        (T["elev"][s] - T["orog"][s]) / 500, T["elev"][s] / 1000, T["orog"][s] / 1000, T["lsm"][s],
        torch.sin(lat), torch.cos(lat), lat.abs(),
        torch.sin(solar), torch.cos(solar), torch.sin(2 * solar), torch.cos(2 * solar),
        torch.sin(doy), torch.cos(doy), torch.log(lead / 24.0),
        (m - 285) / 15, sd, (m - ana0) / 5,
    ], 1).float()
    nb = None
    if use_nbr:
        j = T["nbr"][s]  # [B, K]
        d0 = T["d0"][n[:, None], j]
        b = T["bias"][n[:, None], k[:, None], j]
        ok0, okb = torch.isfinite(d0), torch.isfinite(b)
        dist = T["dist"][s]
        nb = torch.stack([
            torch.nan_to_num(d0) / 3, torch.nan_to_num(b) / 3, ok0.float(), okb.float(),
            torch.log1p(dist / 25), (T["elev"][j] - T["elev"][s][:, None]) / 500,
            T["lsm"][j] - T["lsm"][s][:, None],
            (T["orog"][j] - T["elev"][j]) / 500,
        ], 2)
    own = None
    if use_own:
        d0, b = T["d0"][n, s], T["bias"][n, k, s]
        own = torch.stack([torch.nan_to_num(d0) / 3, torch.nan_to_num(b) / 3,
                           torch.isfinite(d0).float(), torch.isfinite(b).float()], 1)
    return base, nb, own


class Head(nn.Module):
    def __init__(self, use_nbr, use_own, width=96, heads=4):
        super().__init__()
        self.use_nbr, self.use_own, self.heads = use_nbr, use_own, heads
        extra = 0
        if use_nbr:
            self.query = nn.Sequential(nn.Linear(17, 32), nn.GELU(), nn.Linear(32, 16))
            self.key = nn.Sequential(nn.Linear(8, 32), nn.GELU(), nn.Linear(32, 16 + heads))
            self.null = nn.Parameter(torch.zeros(heads))
            extra = heads * 5
        if use_own:
            extra += 4
        self.net = nn.Sequential(nn.Linear(17 + extra, width), nn.GELU(), nn.Linear(width, width), nn.GELU(),
                                 nn.Linear(width, width), nn.GELU(), nn.Linear(width, 3))
        with torch.no_grad():
            self.net[-1].weight *= 0.05
            self.net[-1].bias[:] = torch.tensor([0.0, 0.0, -2.0])

    def forward(self, base, nb, own):
        parts = [base]
        if self.use_nbr:
            q = self.query(base)  # [B, 16]
            key = self.key(nb)  # [B, K, 16 + H]
            score = torch.einsum("bd,bkd->bk", q, key[..., :16])[..., None] / 4 + key[..., 16:]
            # separate attention for the two observation channels, each masked to reporting stations
            outs = []
            for channel, flag in ((0, 2), (1, 3)):
                masked = score.masked_fill(nb[..., flag:flag + 1] == 0, -1e9)
                null = self.null.expand(len(base), 1, -1)
                w = torch.softmax(torch.cat([masked, null], 1), 1)[:, :K]  # [B, K, H]
                outs.append((w * nb[..., channel:channel + 1]).sum(1))  # attended value
                outs.append(w.sum(1))  # how much to trust it
            dist = (score.softmax(1) * nb[..., 4:5]).sum(1)
            parts += outs + [dist]
        if self.use_own:
            parts.append(own)
        out = self.net(torch.cat(parts, 1))
        shift = out[:, 0]
        scale = torch.exp(out[:, 1].clamp(-2, 1.5))
        tau = nn.functional.softplus(out[:, 2])
        return shift, scale, tau


def gaussian_quantiles(M):
    p = (torch.arange(M) + 0.5) / M
    return torch.erfinv(2 * p - 1) * np.sqrt(2)


def apply_head(members, shift, scale, tau):
    """members [B, M] -> corrected members [B, M] in the same member order."""
    mean = members.mean(1, keepdim=True)
    rank = members.argsort(1).argsort(1)
    q = gaussian_quantiles(members.shape[1])[rank]
    return mean + shift[:, None] + scale[:, None] * (members - mean) + tau[:, None] * q


def fair_crps(x, y):
    """x [B, M], y [B] -> [B]."""
    M = x.shape[1]
    srt = x.sort(1).values
    coef = (2 * torch.arange(M) - M + 1).float()
    spread = (srt * coef).sum(1) / (M * (M - 1))
    return (x - y[:, None]).abs().mean(1) - spread


def members_of(D, idx):
    n, k, s = idx.unbind(1)
    return D.T["fc"][n, k, :, s]


def target_of(D, idx):
    n, k, s = idx.unbind(1)
    v = torch.from_numpy(D.inits)[n] + torch.from_numpy(D.leads)[k] // 6
    return D.T["obs"][v, s]


def predict(D, model, idx, batch=16384):
    out = []
    with torch.no_grad():
        for i in range(0, len(idx), batch):
            b = idx[i:i + batch]
            out.append(apply_head(members_of(D, b), *model(*features(D, b, model.use_nbr, model.use_own))))
    return torch.cat(out)


def thin_network(nb, p=0.5, lo=10.0, hi=3000.0):
    """Sparsity augmentation: for a random part of the batch pretend no station reports
    within a random radius (log-uniform), so the head learns when to ignore neighbours."""
    B = len(nb)
    radius = torch.exp(torch.rand(B) * np.log(hi / lo) + np.log(lo))
    radius = torch.where(torch.rand(B) < p, radius, torch.zeros(B))[:, None]
    dist = torch.expm1(nb[..., 4]) * 25
    gone = dist < radius
    nb = nb.clone()
    nb[..., :4] = nb[..., :4].masked_fill(gone[..., None], 0.0)
    nb[..., 4] = torch.log1p(torch.maximum(dist, radius) / 25)
    return nb


def train(D, use_nbr, use_own, seed=0, steps=6000, batch=1024, log="", augment=False):
    torch.manual_seed(seed)
    model = Head(use_nbr, use_own)
    tr = D.samples("train", D.train_st)
    va = D.samples("val", D.train_st)
    va = va[torch.randperm(len(va))[:60000]]
    opt = torch.optim.AdamW(model.parameters(), lr=3e-3, weight_decay=0.01)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, 3e-3, total_steps=steps, pct_start=0.1)
    best, state, start = 1e9, None, time.time()
    for step in range(steps):
        b = tr[torch.randint(len(tr), (batch,))]
        base, nb, own = features(D, b, use_nbr, use_own)
        if augment:
            nb = thin_network(nb)
        x = apply_head(members_of(D, b), *model(base, nb, own))
        loss = fair_crps(x, target_of(D, b)).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        sch.step()
        if (step + 1) % 500 == 0:
            val = fair_crps(predict(D, model, va), target_of(D, va)).mean().item()
            print(f"{log} step {step + 1} train {loss.item():.3f} val {val:.4f} {time.time() - start:.0f}s", flush=True)
            if val < best:
                best, state = val, {k: v.clone() for k, v in model.state_dict().items()}
    model.load_state_dict(state)
    return model


# ---------------------------------------------------------------- baselines
def linear_baseline(D, idx_fit, own):
    """Classical non-neural correction: ridge regression (per lead) of obs - mean on the
    inverse-distance-weighted neighbour innovation and bias (or the station's own), plus
    geography; spread by one global scale and additive Gaussian quantiles fitted by CRPS."""
    def design(idx):
        base, nb, mine = features(D, idx, True, True)
        w = torch.exp(-nb[..., 4])  # decays with distance
        cols = [torch.ones(len(idx), 1), base[:, :14]]
        for channel, flag in ((0, 2), (1, 3)):
            ww = w * nb[..., flag]
            cols.append(((ww * nb[..., channel]).sum(1) / ww.sum(1).clamp_min(1e-6))[:, None])
        if own:
            cols.append(mine[:, :2])
        return torch.cat(cols, 1).double()

    coefs, spreads = [], []
    for k in range(len(D.leads)):
        part = idx_fit[idx_fit[:, 1] == k]
        part = part[torch.randperm(len(part))[:120000]]
        X = design(part)
        r = (target_of(D, part) - members_of(D, part).mean(1)).double()
        A = X.T @ X + 1e-2 * torch.eye(X.shape[1], dtype=torch.double)
        coefs.append(torch.linalg.solve(A, X.T @ r))
        sub = part[:20000]
        mem, shift, y = members_of(D, sub), (design(sub) @ coefs[-1]).float(), target_of(D, sub)
        p = torch.tensor([0.0, 0.0], requires_grad=True)
        opt = torch.optim.Adam([p], 0.05)
        for _ in range(150):
            x = apply_head(mem, shift, p[0].exp().expand(len(sub)), nn.functional.softplus(p[1]).expand(len(sub)))
            loss = fair_crps(x, y).mean()
            opt.zero_grad()
            loss.backward()
            opt.step()
        spreads.append(p.detach())

    def run(idx):
        out = torch.empty(len(idx), members_of(D, idx[:1]).shape[1])
        for k in range(len(D.leads)):
            at = torch.nonzero(idx[:, 1] == k).flatten()
            for i in range(0, len(at), 16384):
                j = at[i:i + 16384]
                shift = (design(idx[j]) @ coefs[k]).float()
                p = spreads[k]
                out[j] = apply_head(members_of(D, idx[j]), shift, p[0].exp().expand(len(j)),
                                    nn.functional.softplus(p[1]).expand(len(j)))
        return out
    return run


# ---------------------------------------------------------------- scoring
def per_sample(x, y):
    M = x.shape[1]
    mean = x.mean(1)
    return {"crps": fair_crps(x, y).numpy(), "se": ((mean - y) ** 2).numpy(),
            "var": (x.var(1) * (M + 1) / M).numpy()}


def summarise(D, idx, scores):
    k = idx[:, 1].numpy()
    out = {}
    for j, lead in enumerate(D.leads):
        m = k == j
        if not m.any():
            continue
        out[str(int(lead))] = {
            "crps": float(scores["crps"][m].mean()),
            "rmse": float(np.sqrt(scores["se"][m].mean())),
            "spread_skill": float(np.sqrt(scores["var"][m].mean() / scores["se"][m].mean())),
            "n": int(m.sum()),
        }
    return out


def reduction_ci(D, idx, a, b, block=5, reps=2000):
    """Percent CRPS reduction of a relative to b per lead, block bootstrap over inits."""
    n, k = idx[:, 0].numpy(), idx[:, 1].numpy()
    rng = np.random.default_rng(1)
    out = {}
    for j, lead in enumerate(D.leads):
        m = k == j
        inits = np.unique(n[m])
        sa = np.bincount(n[m], a[m])[inits]
        sb = np.bincount(n[m], b[m])[inits]
        blocks = [np.arange(i, min(i + block, len(inits))) for i in range(0, len(inits), block)]
        ba = np.array([sa[x].sum() for x in blocks])
        bb = np.array([sb[x].sum() for x in blocks])
        pick = rng.integers(len(blocks), size=(reps, len(blocks)))
        boot = 100 * (1 - ba[pick].sum(1) / bb[pick].sum(1))
        out[str(int(lead))] = [float(100 * (1 - sa.sum() / sb.sum())), float(np.percentile(boot, 2.5)),
                               float(np.percentile(boot, 97.5))]
    return out


def box_mean_crps(D, idx, x, y, seed=0):
    """CRPS of 10-degree box averages: sensitive to the joint (spatial) distribution,
    not only to the marginals.  Also returns the value after destroying the dependence
    by shuffling members independently at every station."""
    n, k, s = idx.numpy().T
    box = (np.floor((D.lat[s] + 90) / 10) * 36 + np.floor((D.lon[s] % 360) / 10)).astype(np.int64)
    key = (n * 8 + k) * 1000 + box
    _, group, count = np.unique(key, return_inverse=True, return_counts=True)
    g = torch.from_numpy(group)
    M = x.shape[1]
    ym = torch.zeros(len(count)).index_add_(0, g, y) / torch.from_numpy(count)
    gen = torch.Generator().manual_seed(seed)
    shuffled = torch.gather(x, 1, torch.rand(x.shape, generator=gen).argsort(1))
    out = []
    keep = torch.from_numpy(count >= 5)
    for arr in (x, shuffled):
        am = torch.zeros(len(count), M).index_add_(0, g, arr) / torch.from_numpy(count)[:, None]
        out.append(float(fair_crps(am[keep], ym[keep]).mean()))
    return {"crps": out[0], "crps_shuffled": out[1], "boxes": int(keep.sum())}


VARIANTS = {
    # name: (neighbour observations, own history)
    "geo": (False, False),
    "oceq": (True, False),
    "oceq_own": (True, True),
    "oceq_aug": (True, False),  # oceq trained with sparsity augmentation
    "oceq_own_aug": (True, True),
}


def evaluate(D, args, variants, stations_eval):
    te = D.samples("test", stations_eval)
    y = target_of(D, te)
    result, scores = {}, {}

    def add(name, x):
        scores[name] = per_sample(x, y)
        result[name] = summarise(D, te, scores[name])
        result[name]["box"] = box_mean_crps(D, te, x, y)
        print(name, {l: round(v["crps"], 3) for l, v in result[name].items() if l != "box"}, flush=True)

    raw = members_of(D, te)
    add("wn2_bilinear", raw + torch.from_numpy(D.fc_raw_offset)[te[:, 2]][:, None])
    add("wn2_lapse", raw)
    fit = D.samples("train", D.train_st)
    add("linear_nbr", linear_baseline(D, fit, False)(te))
    add("linear_own", linear_baseline(D, fit, True)(te))
    for name in variants:
        use_nbr, use_own = VARIANTS[name]
        xs, seed_crps = [], []
        for seed in range(args.seeds):
            model = train(D, use_nbr, use_own, seed, args.steps, log=f"{name}/{seed}", augment=name.endswith("_aug"))
            x = predict(D, model, te)
            seed_crps.append(float(fair_crps(x, y).mean()))
            xs.append(x)
            if args.weights:
                os.makedirs(args.weights, exist_ok=True)
                torch.save({"state": model.state_dict(), "use_nbr": use_nbr, "use_own": use_own},
                           f"{args.weights}/{name}_s{seed}.pt")
        add(name, xs[0])
        result[name]["seed_crps"] = seed_crps
    ci = {}
    for name in scores:
        if name != "wn2_lapse":
            ci[name] = reduction_ci(D, te, scores[name]["crps"], scores["wn2_lapse"]["crps"])
    if "geo" in scores and "oceq_aug" in scores:
        ci["oceq_aug_vs_geo"] = reduction_ci(D, te, scores["oceq_aug"]["crps"], scores["geo"]["crps"])
    if "geo" in scores and "oceq" in scores:
        ci["oceq_vs_geo"] = reduction_ci(D, te, scores["oceq"]["crps"], scores["geo"]["crps"])
        ci["oceq_vs_linear_nbr"] = reduction_ci(D, te, scores["oceq"]["crps"], scores["linear_nbr"]["crps"])
    # skill by distance to the nearest training station (does the head degrade gracefully?)
    near = D.dist[:, 0][te[:, 2].numpy()]
    bins = {}
    for lo, hi in [(0, 25), (25, 50), (50, 100), (100, 250), (250, 20000)]:
        m = (near >= lo) & (near < hi)
        if m.sum() > 500:
            bins[f"{lo}-{hi}"] = {"n": int(m.sum()), **{k: float(v["crps"][m].mean()) for k, v in scores.items()}}
    return {"scores": result, "reduction_vs_wn2_lapse": ci, "by_distance_km": bins, "samples": len(te)}


def refresh_experiment(args):
    """Same forecast, newer station reports: how much does re-running only the head buy?"""
    out = {}
    for hours in (0, 6, 12, 18):
        D = Data(args.data, refresh=hours)
        te = D.samples("test", np.flatnonzero(D.unseen))
        y = target_of(D, te)
        row = {}
        for name in ("oceq", "oceq_own"):
            model = train(D, *VARIANTS[name], 0, args.steps, log=f"refresh{hours}/{name}")
            x = predict(D, model, te)
            row[name] = summarise(D, te, per_sample(x, y))
        row["wn2_lapse"] = summarise(D, te, per_sample(members_of(D, te), y))
        out[str(hours)] = row
    with open(f"{args.out}/station_refresh.json", "w") as f:
        json.dump(out, f, indent=1)


def ablation_experiment(args):
    """Which part of the observation input carries the gain?"""
    global K
    out = {}
    for name, k, drop in [("full", 8, None), ("latest_only", 8, "bias"), ("bias_only", 8, "d0"),
                          ("k3", 3, None), ("k16", 16, None)]:
        K = k
        D = Data(args.data)
        if drop:
            getattr(D, drop)[:] = np.nan  # the tensors share this memory
        te = D.samples("test", np.flatnonzero(D.unseen))
        model = train(D, True, False, 0, args.steps, log=f"ablation/{name}")
        out[name] = summarise(D, te, per_sample(predict(D, model, te), target_of(D, te)))
        with open(f"{args.out}/station_ablation.json", "w") as f:
            json.dump(out, f, indent=1)
    K = 8


def aug_experiment(args):
    """Sparsity augmentation.  Designed after seeing the plain head fail on the held-out
    Europe region, so Europe is a development case; the southern hemisphere is the check."""
    out = {}
    for split in ("southern", "europe", "main"):
        D = Data(args.data, heldout_region=REGIONS.get(split))
        te = D.samples("test", np.flatnonzero(D.unseen))
        y = target_of(D, te)
        runs = [("geo", 3), ("oceq", 3), ("oceq_aug", 3)]
        if split == "main":
            runs.append(("oceq_own_aug", 1))
        scores, row = {}, {}
        for name, seeds in runs:
            per_seed, first = [], None
            for seed in range(seeds):
                model = train(D, *VARIANTS[name], seed, args.steps, log=f"aug/{split}/{name}/{seed}",
                              augment=name.endswith("_aug"))
                x = predict(D, model, te)
                per_seed.append(per_sample(x, y))
                if first is None:
                    first = x
                    if split == "main" and args.weights and name.endswith("_aug"):
                        torch.save({"state": model.state_dict(), "use_nbr": True, "use_own": model.use_own},
                                   f"{args.weights}/{name}_s0.pt")
            # seed-averaged per-sample scores
            scores[name] = {k: np.mean([s[k] for s in per_seed], 0) for k in per_seed[0]}
            row[name] = summarise(D, te, scores[name])
            row[name]["box"] = box_mean_crps(D, te, first, y)
            row[name]["seed_crps"] = [float(s["crps"].mean()) for s in per_seed]
        base = per_sample(members_of(D, te), y)
        row["wn2_lapse"] = summarise(D, te, base)
        cmp = {"oceq_aug_vs_geo": reduction_ci(D, te, scores["oceq_aug"]["crps"], scores["geo"]["crps"]),
               "oceq_vs_geo": reduction_ci(D, te, scores["oceq"]["crps"], scores["geo"]["crps"])}
        for name in scores:
            cmp[name] = reduction_ci(D, te, scores[name]["crps"], base["crps"])
        near = D.dist[:, 0][te[:, 2].numpy()]
        bins = {}
        for lo, hi in [(0, 25), (25, 50), (50, 100), (100, 250), (250, 1000), (1000, 20000)]:
            m = (near >= lo) & (near < hi)
            if m.sum() > 500:
                bins[f"{lo}-{hi}"] = {"n": int(m.sum()), "wn2_lapse": float(base["crps"][m].mean()),
                                      **{k: float(v["crps"][m].mean()) for k, v in scores.items()}}
        out[split] = {"scores": row, "reductions": cmp, "by_distance_km": bins,
                      "unseen_stations": int(D.unseen.sum()), "median_nearest_km": float(np.median(D.dist[D.unseen, 0]))}
        with open(f"{args.out}/station_aug.json", "w") as f:
            json.dump(out, f, indent=1)


REGIONS = {"europe": (35, 72, -12, 40), "southern": (-90, -10, -180, 180)}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="/tmp/st/stations.npz")
    p.add_argument("--out", default="results")
    p.add_argument("--weights", default="weights/station")
    p.add_argument("--seeds", type=int, default=3)
    p.add_argument("--steps", type=int, default=6000)
    p.add_argument("--experiment", default="main", choices=["main", "refresh", "ablation", "aug", *REGIONS])
    args = p.parse_args()
    torch.set_num_threads(int(os.environ.get("THREADS", 2)))
    os.makedirs(args.out, exist_ok=True)
    meta = {}
    if args.experiment == "refresh":
        return refresh_experiment(args)
    if args.experiment == "ablation":
        return ablation_experiment(args)
    if args.experiment == "aug":
        return aug_experiment(args)
    if args.experiment == "main":
        D = Data(args.data)
        res = evaluate(D, args, ["geo", "oceq", "oceq_own"], np.flatnonzero(D.unseen))
        seen = D.samples("test", D.train_st)
        meta["train_stations"] = int((~D.unseen).sum())
    else:
        D = Data(args.data, heldout_region=REGIONS[args.experiment])
        args.seeds, args.weights = 1, ""
        res = evaluate(D, args, ["geo", "oceq"], np.flatnonzero(D.unseen))
    res["setup"] = {
        **meta, "stations": D.S, "unseen_stations": int(D.unseen.sum()), "members": int(D.fc.shape[2]),
        "inits": len(D.inits), "leads": [int(x) for x in D.leads], "rejected_obs_fraction": D.rejected,
        "test": "inits 2022-10-01 .. 2022-12", "train": "valid times 2022-01-16 .. 08-31", "val": "2022-09",
        "seeds": args.seeds, "steps": args.steps,
    }
    with open(f"{args.out}/station_{args.experiment}.json", "w") as f:
        json.dump(res, f, indent=1)


if __name__ == "__main__":
    main()
