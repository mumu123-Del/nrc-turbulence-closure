"""DA-OCEQ: a station query head with a differentiable data-assimilation layer.

The attention head of `st_model` has to *learn* to distrust far-away neighbours and
cannot do so for station densities it never saw.  Here that behaviour is built in:

  1. static head      lapse-adjusted ensemble + geography only; trained first, then frozen
  2. assimilation     optimal interpolation (Gaussian-process posterior) of the
                      neighbouring stations' innovations, with a *learned* covariance
                      (horizontal range, height difference, land/sea contrast,
                      representativeness error), solved per query by batched Cholesky
  3. gated update     member' = static(member) + assimilation update * explained variance

With no informative neighbour the explained variance is exactly zero and the output is
exactly the static head's.  Members keep their rank order (monotone transform).

    python -m wsr.st_assim --data /tmp/st/stations.npz --out results
"""
import argparse
import json
import os
import time

import numpy as np
import torch
from torch import nn

from . import st_model as sm

K = 16  # neighbours offered to the assimilation layer
SCALES = 2  # independent kernels per observation channel


def neighbour_geometry(D):
    """Chord distances (km) between the neighbours of every station, [S, K, K]."""
    u = torch.from_numpy(sm.unit_vectors(D.lat, D.lon).astype(np.float64))
    nb = u[D.T["nbr"]]  # [S, K, 3]
    D.pair_km = (6371 * torch.cdist(nb, nb)).float()


class Assimilation(nn.Module):
    """Batched optimal interpolation with a learned, positive definite covariance.

    C(i, j) = [a M32(r / L1) + (1 - a) M32(r / L2)] * exp(-|dz| / Lz) * exp(-|dland| / Ls)
    observation error variance: softplus(e0 + e1 * |station height - model height|)
    """

    def __init__(self, channels=2, scales=SCALES):
        super().__init__()
        n = channels * scales
        start = torch.tensor([80.0, 300.0]).repeat(channels)[:n]
        self.log_l1 = nn.Parameter(start.log())
        self.log_l2 = nn.Parameter((start * 4).log())
        self.mix = nn.Parameter(torch.zeros(n))
        self.log_lz = nn.Parameter(torch.full((n,), float(np.log(800.0))))
        self.log_ls = nn.Parameter(torch.full((n,), float(np.log(2.0))))
        self.e0 = nn.Parameter(torch.full((n,), 0.0))
        self.e1 = nn.Parameter(torch.full((n,), 0.5))
        self.channels, self.scales = channels, scales

    def kernel(self, p, km, dz, dl):
        def matern(length):
            r = np.sqrt(3) * km / length
            return (1 + r) * torch.exp(-r)

        a = torch.sigmoid(self.mix[p])
        horizontal = a * matern(self.log_l1[p].exp()) + (1 - a) * matern(self.log_l2[p].exp())
        return horizontal * torch.exp(-dz / self.log_lz[p].exp() - dl / self.log_ls[p].exp())

    def forward(self, D, idx):
        """-> estimate [B, channels * scales], explained variance fraction (same shape)."""
        T = D.T
        n, k, s = idx.unbind(1)
        j = T["nbr"][s]  # [B, K]
        km_q, km_p = T["dist"][s], D.pair_km[s]
        z, land = T["elev"][j], T["lsm"][j]
        dz_q, dl_q = (z - T["elev"][s][:, None]).abs(), (land - T["lsm"][s][:, None]).abs()
        dz_p, dl_p = (z[:, :, None] - z[:, None, :]).abs(), (land[:, :, None] - land[:, None, :]).abs()
        rough = (T["orog"][j] - z).abs() / 500
        values = [T["d0"][n[:, None], j], T["bias"][n[:, None], k[:, None], j]]
        eye = torch.eye(j.shape[1])
        est, var = [], []
        for c in range(self.channels):
            y = values[c]
            ok = torch.isfinite(y).float()
            y = torch.nan_to_num(y) / 3
            for m in range(self.scales):
                p = c * self.scales + m
                noise = nn.functional.softplus(self.e0[p] + self.e1[p] * rough) + 1e-3
                # silent neighbours are decoupled: unit diagonal, no correlation, no weight
                C = self.kernel(p, km_p, dz_p, dl_p) * ok[:, :, None] * ok[:, None, :]
                C = C + torch.diag_embed(noise * ok + (1 - ok)) + 1e-4 * eye
                c_q = self.kernel(p, km_q, dz_q, dl_q) * ok
                w = torch.cholesky_solve(c_q[..., None], torch.linalg.cholesky(C))[..., 0]
                est.append((w * y).sum(1))
                var.append((w * c_q).sum(1).clamp(0, 1))
        return torch.stack(est, 1), torch.stack(var, 1)


class DAHead(nn.Module):
    """Frozen static head plus a gated assimilation update."""

    def __init__(self, static, use_own, width=96, gate=True):
        super().__init__()
        self.static = static.requires_grad_(False)
        self.use_nbr, self.use_own, self.gate = True, use_own, gate
        self.oi = Assimilation()
        n = 2 * SCALES
        inputs = 17 + 3 * n + (4 if use_own else 0)
        self.net = nn.Sequential(nn.Linear(inputs, width), nn.GELU(), nn.Linear(width, width), nn.GELU(),
                                 nn.Linear(width, width), nn.GELU(), nn.Linear(width, n + 3))
        with torch.no_grad():
            self.net[-1].weight *= 0.05
            self.net[-1].bias[:] = 0.0

    def forward(self, D, idx):
        base, _, own = sm.features(D, idx, False, self.use_own)
        with torch.no_grad():
            shift, scale, tau = self.static(base, None, None)
        est, var = self.oi(D, idx)
        parts = [base, est, var, est * var]
        trust = var.max(1).values
        if self.use_own:
            parts.append(own)
            trust = torch.maximum(trust, own[:, 2:].max(1).values)
        if not self.gate:  # ablation: no structural fallback
            trust = torch.ones_like(trust)
        out = self.net(torch.cat(parts, 1))
        n = est.shape[1]
        # linear use of the analysis increments (vanish with them) + gated nonlinear part
        shift = shift + 3 * ((out[:, :n] + 0.25) * est).sum(1) + trust * out[:, n]
        scale = scale * torch.exp(trust * out[:, n + 1].clamp(-2, 1.5))
        tau = tau * torch.exp(trust * out[:, n + 2].clamp(-3, 3))
        return shift, scale, tau


def predict(D, model, idx, batch=4096):
    out = []
    with torch.no_grad():
        for i in range(0, len(idx), batch):
            b = idx[i:i + batch]
            out.append(sm.apply_head(sm.members_of(D, b), *model(D, b)))
    return torch.cat(out)


def train_da(D, static, use_own, seed, steps, log="", gate=True, batch=1024):
    torch.manual_seed(100 + seed)
    model = DAHead(static, use_own, gate=gate)
    tr = D.samples("train", D.train_st)
    va = D.samples("val", D.train_st)
    va = va[torch.randperm(len(va))[:20000]]
    opt = torch.optim.AdamW([
        {"params": model.net.parameters(), "lr": 3e-3, "weight_decay": 0.01},
        {"params": model.oi.parameters(), "lr": 2e-2, "weight_decay": 0.0},
    ])
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, [3e-3, 2e-2], total_steps=steps, pct_start=0.1)
    best, state, start = 1e9, None, time.time()
    for step in range(steps):
        b = tr[torch.randint(len(tr), (batch,))]
        x = sm.apply_head(sm.members_of(D, b), *model(D, b))
        loss = sm.fair_crps(x, sm.target_of(D, b)).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
        sch.step()
        if (step + 1) % 500 == 0:
            val = sm.fair_crps(predict(D, model, va), sm.target_of(D, va)).mean().item()
            print(f"{log} step {step + 1} train {loss.item():.3f} val {val:.4f} {time.time() - start:.0f}s", flush=True)
            if val < best:
                best, state = val, {k: v.clone() for k, v in model.state_dict().items()}
    model.load_state_dict(state)
    model.best_val = best
    return model


REGIONS = {
    # development: the plain observation head was seen to fail here in the previous round
    "europe": (35, 72, -12, 40),
    "southern": (-90, -10, -180, 180),
    # confirmation: never held out before this experiment (see PREREGISTRATION.md)
    "namerica": (25, 50, -130, -60),
    "eastasia": (18, 50, 100, 146),
    "main": None,
}


def load(path, split):
    sm.K = K
    D = sm.Data(path, heldout_region=REGIONS[split])
    neighbour_geometry(D)
    return D


def run_split(args, split):
    D = load(args.data, split)
    te = D.samples("test", np.flatnonzero(D.unseen))
    y = sm.target_of(D, te)
    scores, row, params = {}, {}, {}
    names = args.variants.split(",")
    if split == "main":
        names += ["oceq_own", "da_own"]
    statics = {}
    for name in names:
        per_seed, vals, first = [], [], None
        for seed in range(args.seeds):
            tag = f"{split}/{name}/{seed}"
            if name.startswith("da"):
                if seed not in statics:
                    statics[seed] = sm.train(D, False, False, seed, args.steps, log=f"{split}/geo/{seed}")
                model = train_da(D, statics[seed], name.startswith("da_own"), seed, args.da_steps,
                                 log=tag, gate=not name.endswith("_nogate"))
                x = predict(D, model, te)
                vals.append(model.best_val)
                params[tag] = {k: v.detach().tolist() for k, v in model.oi.state_dict().items()}
            else:
                model = sm.train(D, *sm.VARIANTS[name], seed, args.steps, log=tag, augment=name.endswith("_aug"))
                x = sm.predict(D, model, te)
                if name == "geo":
                    statics[seed] = model
            if split == "main":
                os.makedirs(args.weights, exist_ok=True)
                torch.save({"state": model.state_dict(), "variant": name}, f"{args.weights}/{name}_k{K}_s{seed}.pt")
            per_seed.append(sm.per_sample(x, y))
            if first is None:
                first = x
        scores[name] = {k: np.mean([s[k] for s in per_seed], 0) for k in per_seed[0]}
        row[name] = sm.summarise(D, te, scores[name])
        row[name]["box"] = sm.box_mean_crps(D, te, first, y)
        row[name]["seed_crps"] = [float(s["crps"].mean()) for s in per_seed]
        row[name]["crps_all"] = float(scores[name]["crps"].mean())
        if vals:
            row[name]["val_crps"] = vals
        print(split, name, row[name]["crps_all"], flush=True)
        save(args, split, D, te, y, scores, row, params)


def save(args, split, D, te, y, scores, row, params):
    base = sm.per_sample(sm.members_of(D, te), y)
    row = dict(row, wn2_lapse=sm.summarise(D, te, base))
    row["wn2_lapse"]["crps_all"] = float(base["crps"].mean())
    cmp = {}
    for a in scores:
        for b in ("geo", "oceq", "oceq_aug", "oceq_own"):
            if b in scores and a != b:
                cmp[f"{a}_vs_{b}"] = sm.reduction_ci(D, te, scores[a]["crps"], scores[b]["crps"])
        cmp[f"{a}_vs_wn2_lapse"] = sm.reduction_ci(D, te, scores[a]["crps"], base["crps"])
    near = D.dist[:, 0][te[:, 2].numpy()]
    bins = {}
    for lo, hi in [(0, 25), (25, 50), (50, 100), (100, 250), (250, 1000), (1000, 20000)]:
        m = (near >= lo) & (near < hi)
        if m.sum() > 500:
            bins[f"{lo}-{hi}"] = {"n": int(m.sum()), "wn2_lapse": float(base["crps"][m].mean()),
                                  **{k: float(v["crps"][m].mean()) for k, v in scores.items()}}
    out = {"scores": row, "reductions": cmp, "by_distance_km": bins, "samples": len(te),
           "unseen_stations": int(D.unseen.sum()), "train_stations": int((~D.unseen).sum()),
           "median_nearest_km": float(np.median(D.dist[D.unseen, 0])), "oi_parameters": params,
           "setup": {"seeds": args.seeds, "steps": args.steps, "da_steps": args.da_steps, "K": K}}
    with open(f"{args.out}/assim_{split}.json", "w") as f:
        json.dump(out, f, indent=1)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="/tmp/st/stations.npz")
    p.add_argument("--out", default="results")
    p.add_argument("--weights", default="weights/assim")
    p.add_argument("--splits", default="southern,europe,namerica,eastasia,main")
    p.add_argument("--variants", default="geo,oceq,oceq_aug,da,da_nogate")
    p.add_argument("--seeds", type=int, default=2)
    p.add_argument("--steps", type=int, default=5000)
    p.add_argument("--da-steps", type=int, default=2500)
    args = p.parse_args()
    torch.set_num_threads(int(os.environ.get("THREADS", 2)))
    os.makedirs(args.out, exist_ok=True)
    for split in args.splits.split(","):
        run_split(args, split)


if __name__ == "__main__":
    main()
