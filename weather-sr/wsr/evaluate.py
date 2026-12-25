"""Score all trained runs and baselines on the held-out years 2020-2021.

    python -m wsr.evaluate --data /tmp/wsr-data --runs runs --out results

Truth is ERA5 0.25 degree; the input is its area-weighted 1.5 degree block mean.
"""
import argparse
import json
import os

import numpy as np
import torch

from . import common, ops
from .data import VARS, timestamp
from .model import Downscaler

DETERMINISTIC = ["plain", "cons", "cons_dtr", "cons_prior", "full"]
ENSEMBLES = ["ensemble", "ensemble_transfer"]
MEMBERS = 8


def load_model(path):
    ck = torch.load(path, weights_only=False)
    cfg = dict(ck["config"])
    model = Downscaler(**cfg)
    model.load_state_dict(ck["model"])
    return model.eval(), ck["stats"]


def fit_lapse(train):
    """Least-squares elevation correction for 2 m temperature (K per km of sub-grid height)."""
    num = den = 0.0
    z = train.static[1]  # sub-grid height anomaly, km
    for i in range(0, len(train.raw), 4):
        t = train.physical(np.array([i]))[:, :1]
        res = t - ops.smooth_up(ops.coarsen(t, train.w))
        num += float((res[0, 0] * z).sum())
        den += float((z * z).sum())
    return num / den


class Score:
    """Latitude-weighted scores, keeping one value per test time for significance tests."""

    def __init__(self, lat_w):
        self.w = lat_w / lat_w.mean()
        self.mse, self.mae, self.crps, self.var, self.hf, self.hf_true = [], [], [], [], [], []
        self.cons = torch.zeros(4)

    def mean(self, x):
        return (x * self.w).mean((-2, -1))

    def add(self, members, truth, coarse, region_w):
        """members (M,4,H,W), truth (1,4,H,W), all physical units."""
        M = len(members)
        mu = members.mean(0, keepdim=True)
        self.mse.append(self.mean((mu - truth) ** 2)[0])
        self.mae.append(self.mean((mu - truth).abs())[0])
        if M == 1:
            self.crps.append(self.mae[-1])
        else:
            skill = (members - truth).abs().mean(0)
            spread = sum((members - members[i:i + 1]).abs().sum(0) for i in range(M))
            self.crps.append(self.mean(skill - spread / (2 * M * (M - 1))))
            self.var.append(self.mean(members.var(0, unbiased=True)))
        err = (ops.coarsen(members.double(), region_w.double()) - coarse.double()).abs()
        self.cons = torch.maximum(self.cons, err.amax((0, 2, 3)).float())
        self.hf.append(high_freq_power(members[:1])[0])
        self.hf_true.append(high_freq_power(truth)[0])

    def summary(self):
        mse = torch.stack(self.mse)
        out = {"rmse": mse.mean(0).sqrt().tolist(),
               "mae": torch.stack(self.mae).mean(0).tolist(),
               "crps": torch.stack(self.crps).mean(0).tolist(),
               "conservation_max_error": self.cons.tolist(),
               "small_scale_power_ratio": (torch.stack(self.hf).sum(0)
                                           / torch.stack(self.hf_true).sum(0)).tolist()}
        if self.var:
            M = MEMBERS
            var = torch.stack(self.var).mean(0)
            out["spread_skill"] = (var * (M + 1) / M / mse.mean(0)).sqrt().tolist()
        return out


def high_freq_power(x):
    """Spectral power at wavelengths shorter than two coarse cells (< 3 degrees)."""
    H, W = x.shape[-2:]
    win = torch.hann_window(H)[:, None] * torch.hann_window(W)[None, :]
    x = x - x.mean((-2, -1), keepdim=True)
    p = torch.fft.rfft2(x * win).abs() ** 2
    k = torch.sqrt(torch.fft.fftfreq(H)[:, None] ** 2 + torch.fft.rfftfreq(W)[None, :] ** 2)
    return (p * (k > 1 / 12)).sum((-2, -1))


def block_bootstrap(a, b, block=12, n=4000, seed=1):
    """Relative RMSE change of a versus b (negative = a better), 95% interval.

    a, b: (T,4) per-time MSE. Blocks of 12 test times (about 39 days) respect autocorrelation.
    """
    rng = np.random.default_rng(seed)
    T = len(a)
    starts = rng.integers(0, T, (n, T // block + 1))
    idx = ((starts[:, :, None] + np.arange(block)) % T).reshape(n, -1)[:, :T]
    boot = np.sqrt(a[idx].mean(1) / b[idx].mean(1)) - 1
    point = np.sqrt(a.mean(0) / b.mean(0)) - 1
    lo, hi = np.percentile(boot, [2.5, 97.5], axis=0)
    return {"change": point.tolist(), "low": lo.tolist(), "high": hi.tolist()}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="data")
    p.add_argument("--runs", default="runs")
    p.add_argument("--out", default="results")
    p.add_argument("--limit", type=int, default=0, help="use only the first N test times")
    a = p.parse_args()
    torch.set_num_threads(4)
    torch.manual_seed(123)
    os.makedirs(a.out, exist_ok=True)

    train = common.Region(a.data, "train", "eastasia")
    models = {n: load_model(f"{a.runs}/{n}/model.pt") for n in DETERMINISTIC + ENSEMBLES
              if os.path.exists(f"{a.runs}/{n}/model.pt")}
    st = common.compute_stats(train)
    coef = common.fit_prior(train, st)
    lapse = fit_lapse(train)
    np.savez_compressed(f"{a.out}/prior_eastasia.npz", coef=coef.numpy())
    report = {"variables": VARS, "units": ["K", "m/s", "m/s", "Pa"], "lapse_K_per_km": lapse,
              "members": MEMBERS, "regions": {}, "significance": {}}

    for name in ["eastasia", "europe", "namerica"]:
        reg = common.Region(a.data, "test", name)
        local = name == "eastasia"  # per-pixel prior exists only where training data exists
        names = ["bicubic", "lapse"] + (["pixel_regression"] if local else []) + [
            m for m in models if local or not models[m][0].prior]
        lat_w = reg.w
        scores = {n: Score(lat_w) for n in names}
        N = len(reg.raw) if not a.limit else min(a.limit, len(reg.raw))
        for t in range(N):
            idx = np.array([t])
            with torch.no_grad():
                inputs, y = common.full_batch(reg, st, idx, coef if local else None)
                coarse_n, base, static, tf, prior, w = inputs
                truth = reg.physical(idx)
                coarse = ops.coarsen(truth, reg.w)
                phys = lambda z: z * st["std"] + st["mean"]
                fields = {"bicubic": phys(base)}
                lp = phys(base).clone()
                lp[:, 0] += lapse * static[:, 1]
                fields["lapse"] = lp
                if local:
                    fields["pixel_regression"] = phys(base + prior * st["res_std"])
                for n, (m, mst) in models.items():
                    if n not in scores:
                        continue
                    if m.noise:
                        rep = [z.expand(MEMBERS, *z.shape[1:]) for z in inputs]
                        fields[n] = phys(m(*rep, mst["res_std"]))
                    else:
                        fields[n] = phys(m(*inputs, mst["res_std"]))
                for n, f in fields.items():
                    scores[n].add(f, truth, coarse, reg.w)
            if t % 50 == 0:
                print(name, t, "/", N, flush=True)
        report["regions"][name] = {n: s.summary() for n, s in scores.items()}
        report["test_samples"] = N
        mse = {n: torch.stack(s.mse).numpy() for n, s in scores.items()}
        pairs = [("cons", "plain"), ("cons_dtr", "cons"), ("full", "cons_prior"),
                 ("cons_prior", "cons"), ("full", "pixel_regression"),
                 ("cons_dtr", "bicubic"), ("full", "plain"), ("ensemble", "full"),
                 ("ensemble_transfer", "cons_dtr")]
        report["significance"][name] = {f"{x} vs {y}": block_bootstrap(mse[x], mse[y])
                                        for x, y in pairs if x in mse and y in mse}
        json.dump(report, open(f"{a.out}/metrics.json", "w"), indent=1)
    report["test_period"] = [str(timestamp(reg.times[0])), str(timestamp(reg.times[N - 1]))]
    json.dump(report, open(f"{a.out}/metrics.json", "w"), indent=1)
    print("done")


if __name__ == "__main__":
    main()
