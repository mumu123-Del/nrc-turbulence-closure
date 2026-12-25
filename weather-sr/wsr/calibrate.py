"""Member-by-member neural calibration on top of real WeatherNext 2 (FGN) forecasts.

    python -m wsr.calibrate --fgn /tmp/fgn --wsr /tmp/wsr-data --truth t0 --out results

Each member becomes  mu + delta + s * (x - mu), where mu is the ensemble mean and
the small CNN predicts delta and s from (mean, spread, terrain, time, lead). Member
spatial structure is preserved. Trained with the fair CRPS.

Split by valid date (strictly chronological, 2022):
  train  Jan 1 - Aug 19     validation  Aug 20 - 31     test  init from Sep 1
Baselines: raw FGN, and per-pixel bias removal + spread factor fitted on each
region's own Jan-Aug history (shrinkage and spread tuned on validation).
"""
import argparse
import json
import math
import os

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from . import ops
from .data import OFFSET, REGIONS, SCALE, VARS
from .fgn import LEADS, MEMBERS, steps_before_2022

VAL_START, TEST_START = 231 * 4, 243 * 4  # 6 h steps since 2022-01-01
SCALE_T = torch.tensor(SCALE)[:, None, None]
OFFSET_T = torch.tensor(OFFSET)[:, None, None]
PATCH = 96


class Data:
    def __init__(self, fgn, wsr, region, truth):
        s = np.load(f"{wsr}/static_{region}.npz")
        self.lat, self.lon = s["lat"], s["lon"]
        self.w = ops.area_weights(self.lat)
        self.static = ops.static_features(s["z"], s["lsm"], self.lat, self.w)
        idx = np.load(f"{fgn}/index.npz")
        self.inits = idx["inits"]
        self.fc = np.load(f"{fgn}/fc_{region}.npy", mmap_mode="r")
        self.tr = np.load(f"{fgn}/{truth}_{region}.npy", mmap_mode="r")
        pairs = [(n, k) for n in range(len(self.inits)) for k in range(len(LEADS))]
        valid = {p: self.inits[p[0]] + LEADS[p[1]] // 6 for p in pairs}
        self.split = {
            "train": [p for p in pairs if valid[p] < VAL_START],
            "val": [p for p in pairs if VAL_START <= valid[p] < TEST_START and self.inits[p[0]] < TEST_START],
            "test": [p for p in pairs if self.inits[p[0]] >= TEST_START],
        }

    def time(self, n, k):
        """6 h steps since 1959 of the valid time."""
        return steps_before_2022(1959) + int(self.inits[n]) + LEADS[k] // 6

    def members(self, n, k, rows=slice(None), cols=slice(None)):
        x = torch.from_numpy(np.array(self.fc[n, k][..., rows, cols], np.float32))
        return x * SCALE_T + OFFSET_T

    def truth(self, n, k, rows=slice(None), cols=slice(None)):
        x = torch.from_numpy(np.array(self.tr[n, k][..., rows, cols], np.float32))
        return x * SCALE_T + OFFSET_T


def statistics(data):
    """Field normalisation and per-lead error scale of the ensemble mean (training split)."""
    total = torch.zeros(4)
    sq = torch.zeros(4)
    err = torch.zeros(len(LEADS), 4)
    count = torch.zeros(len(LEADS))
    pairs = data.split["train"]
    for n, k in pairs:
        y = data.truth(n, k)
        total += y.mean((1, 2))
        sq += y.pow(2).double().mean((1, 2)).float()
        err[k] += (data.members(n, k).mean(0) - y).pow(2).mean((1, 2))
        count[k] += 1
    mean = total / len(pairs)
    std = torch.stack([(data.truth(n, k) - mean[:, None, None]).pow(2).mean((1, 2))
                       for n, k in pairs]).mean(0).sqrt()
    return {"mean": mean, "std": std, "ref": (err / count[:, None]).sqrt()}


class Calibrator(nn.Module):
    def __init__(self, width=32, dilations=(1, 2, 4, 8, 1)):
        super().__init__()
        # mean(4) + mean detail(4) + log spread(4) + static(7) + time(4) + lead(3)
        self.stem = nn.Conv2d(26 * 4, width, 3, padding=1)
        self.blocks = nn.ModuleList(nn.Conv2d(width, width, 3, padding=d, dilation=d) for d in dilations)
        self.head = nn.Conv2d(width, 8 * 4, 3, padding=1)
        nn.init.zeros_(self.head.weight)  # start exactly at the raw forecast
        nn.init.zeros_(self.head.bias)

    def forward(self, x):
        h = self.stem(F.pixel_unshuffle(x, 2))
        for block in self.blocks:
            h = h + block(F.gelu(h))
        out = F.pixel_shuffle(self.head(F.gelu(h)), 2)
        return out[:, :4], out[:, 4:].clamp(-1.5, 1.5)


def features(members, static, time, lon, k, st):
    """members (M,4,H,W) physical -> (1,26,H,W)."""
    mu = members.mean(0)
    spread = members.std(0)
    ref = st["ref"][k][:, None, None]
    m = (mu - st["mean"][:, None, None]) / st["std"][:, None, None]
    detail = (mu[None] - ops.smooth_up(ops.coarsen(mu[None], ops.area_weights(np.zeros(mu.shape[-2]))))
              )[0] / ref
    H, W = mu.shape[-2:]
    tf = ops.time_features([time], lon)[0].expand(-1, H, -1)
    lead = F.one_hot(torch.tensor(k), len(LEADS)).float()[:, None, None].expand(-1, H, W)
    return torch.cat([m, detail, (spread / ref + 0.05).log(), static, tf, lead])[None]


def apply(model, data, n, k, st, rows=slice(None), cols=slice(None)):
    x = data.members(n, k, rows, cols)
    feats = features(x, data.static[:, rows, cols], data.time(n, k), data.lon[cols], k, st)
    delta, logs = model(feats)
    mu = x.mean(0, keepdim=True)
    ref = st["ref"][k][None, :, None, None]
    return mu + delta * ref + logs.exp() * (x - mu)


def fair_crps(members, truth):
    """Pointwise fair CRPS, unbiased with respect to ensemble size. (4,H,W)."""
    M = len(members)
    skill = (members - truth).abs().mean(0)
    spread = sum((members - members[i]).abs().sum(0) for i in range(M))
    return skill - spread / (2 * M * (M - 1))


def train(model, datasets, st, steps, path, seed=0, lr=2e-3, batch=6):
    """Resumable: continues from `path` if it exists."""
    torch.manual_seed(seed)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=0.05)
    start, best, best_state = 0, 1e9, None
    if os.path.exists(path):
        ck = torch.load(path, weights_only=False)
        model.load_state_dict(ck["model"])
        opt.load_state_dict(ck["opt"])
        start, best, best_state = ck["step"], ck["best"], ck["best_state"]
    for step in range(start, steps):
        rng = np.random.default_rng([seed, step])
        lr_t = lr * min(1.0, (step + 1) / 100) * (0.5 * (1 + math.cos(math.pi * step / steps)) * 0.98 + 0.02)
        for g in opt.param_groups:
            g["lr"] = lr_t
        loss = 0.0
        opt.zero_grad()
        for _ in range(batch):
            d = datasets[int(rng.integers(len(datasets)))]
            n, k = d.split["train"][int(rng.integers(len(d.split["train"])))]
            H, W = d.tr.shape[-2:]
            i = int(rng.integers((H - PATCH) // 6 + 1)) * 6
            j = int(rng.integers((W - PATCH) // 6 + 1)) * 6
            rows, cols = slice(i, i + PATCH), slice(j, j + PATCH)
            out = apply(model, d, n, k, st, rows, cols)
            ref = st["ref"][k][:, None, None]
            item = (fair_crps(out, d.truth(n, k, rows, cols)) / ref).mean() / batch
            item.backward()
            loss += float(item)
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        if (step + 1) % 100 == 0 or step + 1 == steps:
            with torch.no_grad():  # validation on the training region(s), used for model selection
                v = []
                for d in datasets:
                    for n, k in d.split["val"][::2]:
                        ref = st["ref"][k][:, None, None]
                        v.append(float((fair_crps(apply(model, d, n, k, st), d.truth(n, k)) / ref).mean()))
            score = float(np.mean(v))
            if score < best:
                best = score
                best_state = {key: t.clone() for key, t in model.state_dict().items()}
            torch.save({"model": model.state_dict(), "opt": opt.state_dict(), "step": step + 1,
                        "best": best, "best_state": best_state}, path)
            print(f"  step {step + 1} loss {loss:.4f} val {score:.4f} best {best:.4f}", flush=True)
    model.load_state_dict(best_state)
    return model.eval()


class PixelCalibration:
    """Per-pixel, per-lead bias (shrunk by alpha) and a spread factor, tuned on validation."""

    def __init__(self, data):
        H, W = data.tr.shape[-2:]
        bias = torch.zeros(len(LEADS), 4, H, W)
        count = torch.zeros(len(LEADS))
        for n, k in data.split["train"]:
            bias[k] += data.members(n, k).mean(0) - data.truth(n, k)
            count[k] += 1
        self.bias = bias / count[:, None, None, None]
        alphas, factors = [0.0, 0.25, 0.5, 0.75, 1.0], [0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5]
        score = torch.zeros(len(LEADS), 4, len(alphas), len(factors))
        for n, k in data.split["val"]:
            x, y = data.members(n, k)[..., ::2, ::2], data.truth(n, k)[..., ::2, ::2]
            mu = x.mean(0, keepdim=True)
            for a, alpha in enumerate(alphas):
                for f, factor in enumerate(factors):
                    out = mu - alpha * self.bias[k][..., ::2, ::2] + factor * (x - mu)
                    score[k, :, a, f] += fair_crps(out, y).mean((1, 2))
        best = score.flatten(2).argmin(2)
        self.alpha = torch.tensor(alphas)[best // len(factors)]
        self.factor = torch.tensor(factors)[best % len(factors)]

    def __call__(self, data, n, k):
        x = data.members(n, k)
        mu = x.mean(0, keepdim=True)
        return (mu - self.alpha[k][:, None, None] * self.bias[k]
                + self.factor[k][:, None, None] * (x - mu))


class Hybrid:
    """Member-wise blend of pixel and neural calibration; weight per lead and variable from validation."""

    def __init__(self, data, pixel, neural):
        self.pixel, self.neural = pixel, neural
        weights = [0.0, 0.25, 0.5, 0.75, 1.0]
        score = torch.zeros(len(LEADS), 4, len(weights))
        with torch.no_grad():
            for n, k in data.split["val"]:
                a, b, y = pixel(data, n, k), neural(data, n, k), data.truth(n, k)
                for i, q in enumerate(weights):
                    score[k, :, i] += fair_crps((1 - q) * a + q * b, y).mean((1, 2))
        self.q = torch.tensor(weights)[score.argmin(2)]

    def __call__(self, data, n, k):
        q = self.q[k][:, None, None]
        return (1 - q) * self.pixel(data, n, k) + q * self.neural(data, n, k)


def score_fields(data, predict):
    """Per test field, latitude-weighted fair CRPS, MSE of the mean and member variance."""
    w = data.w / data.w.mean()
    crps, mse, var = [], [], []
    with torch.no_grad():
        for n, k in data.split["test"]:
            out, y = predict(data, n, k), data.truth(n, k)
            crps.append((fair_crps(out, y) * w).mean((1, 2)))
            mse.append(((out.mean(0) - y) ** 2 * w).mean((1, 2)))
            var.append((out.var(0) * w).mean((1, 2)))
    return {"crps": torch.stack(crps).numpy(), "mse": torch.stack(mse).numpy(),
            "var": torch.stack(var).numpy()}


def bootstrap(a, b, n=4000, block=4, seed=1):
    """Relative change of mean score a vs b over initial times (moving blocks), 95% interval.

    a, b: (inits, leads, 4)."""
    rng = np.random.default_rng(seed)
    T = len(a)
    starts = rng.integers(0, T, (n, T // block + 1))
    idx = ((starts[:, :, None] + np.arange(block)) % T).reshape(n, -1)[:, :T]
    am, bm = a.mean(1), b.mean(1)
    boot = am[idx].mean(1) / bm[idx].mean(1) - 1
    return {"change": (am.mean(0) / bm.mean(0) - 1).tolist(),
            "low": np.percentile(boot, 2.5, 0).tolist(), "high": np.percentile(boot, 97.5, 0).tolist()}


def summarise(s):
    shape = (-1, len(LEADS), 4)
    crps, mse, var = (s[key].reshape(shape) for key in ("crps", "mse", "var"))
    M = MEMBERS
    return {"crps": crps.mean(0).tolist(), "rmse": np.sqrt(mse.mean(0)).tolist(),
            "spread_skill": np.sqrt(var.mean(0) * (M + 1) / M / mse.mean(0)).tolist()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fgn", default="/tmp/fgn")
    p.add_argument("--wsr", default="/tmp/wsr-data")
    p.add_argument("--truth", default="t0", choices=["t0", "era5"])
    p.add_argument("--steps", type=int, default=1500)
    p.add_argument("--out", default="results")
    p.add_argument("--runs", default="/tmp/runs")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    os.makedirs(a.runs, exist_ok=True)

    data = {r: Data(a.fgn, a.wsr, r, a.truth) for r in REGIONS}
    st = statistics(data["eastasia"])
    models = {}
    for name, train_regions in [("neural_ea", ["eastasia"]), ("neural_all", list(REGIONS))]:
        print(name, flush=True)
        torch.manual_seed(0)
        models[name] = train(Calibrator(), [data[r] for r in train_regions], st, a.steps,
                             f"{a.runs}/{name}_{a.truth}.resume.pt")
        torch.save({"model": models[name].state_dict(), "stats": st, "trained_on": train_regions,
                    "truth": a.truth}, f"weights/{name}_{a.truth}.pt")

    result = {"truth": a.truth, "variables": VARS, "leads": LEADS, "members": MEMBERS,
              "test_inits": len(data["eastasia"].split["test"]) // len(LEADS),
              "train_fields": len(data["eastasia"].split["train"]), "regions": {}}
    for r, d in data.items():
        print("scoring", r, flush=True)
        pixel = PixelCalibration(d)
        methods = {
            "fgn": lambda d, n, k: d.members(n, k),
            "pixel": pixel,
            "neural_ea": lambda d, n, k: apply(models["neural_ea"], d, n, k, st),
            "neural_all": lambda d, n, k: apply(models["neural_all"], d, n, k, st),
        }
        methods["hybrid"] = Hybrid(d, pixel, methods["neural_all"])
        scores = {name: score_fields(d, fn) for name, fn in methods.items()}
        shape = (-1, len(LEADS), 4)
        result["regions"][r] = {
            "methods": {name: summarise(s) for name, s in scores.items()},
            "vs_fgn": {name: bootstrap(s["crps"].reshape(shape), scores["fgn"]["crps"].reshape(shape))
                       for name, s in scores.items() if name != "fgn"},
            "hybrid_vs_pixel": bootstrap(scores["hybrid"]["crps"].reshape(shape),
                                         scores["pixel"]["crps"].reshape(shape)),
        }
        for name, s in scores.items():
            change = (s["crps"].mean(0) / scores["fgn"]["crps"].mean(0) - 1) * 100
            print(f"  {name:11s} CRPS vs FGN %: " + " ".join(f"{c:+.1f}" for c in change), flush=True)
    json.dump(result, open(f"{a.out}/fgn_{a.truth}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
