"""Probabilistic baseline for the CRPS ensembles: deterministic net + Gaussian error bars.

The standard deviation is estimated on the 2019 validation year only: per pixel for
the training region, and as one number per variable for the unseen regions.
The Gaussian CRPS is evaluated in closed form on the 2020-2021 test set.

    python -m wsr.dressing --data /tmp/wsr-data --runs runs --results results
"""
import argparse
import json
import math

import numpy as np
import torch

from . import common
from .evaluate import load_model


def gaussian_crps(mu, sigma, y):
    z = (y - mu) / sigma
    pdf = torch.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)
    cdf = 0.5 * (1 + torch.erf(z / math.sqrt(2)))
    return sigma * (z * (2 * cdf - 1) + 2 * pdf - 1 / math.sqrt(math.pi))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="data")
    p.add_argument("--runs", default="runs")
    p.add_argument("--results", default="results")
    a = p.parse_args()
    torch.set_num_threads(4)
    train = common.Region(a.data, "train", "eastasia")
    val = common.Region(a.data, "val", "eastasia")
    st = common.compute_stats(train)
    coef = common.fit_prior(train, st)
    out = {}
    for name, det, ens, use_prior in [("full", "full", "ensemble", True),
                                      ("cons_dtr", "cons_dtr", "ensemble_transfer", False)]:
        model, mst = load_model(f"{a.runs}/{det}/model.pt")

        def predict(reg, i, c):
            with torch.no_grad():
                inputs, _ = common.full_batch(reg, st, np.array([i]), c)
                return model(*inputs, mst["res_std"]) * st["std"] + st["mean"]

        c = coef if use_prior else None
        sq = sum((predict(val, i, c) - val.physical(np.array([i]))) ** 2 for i in range(len(val.raw)))
        sigma_pixel = (sq / len(val.raw)).sqrt()
        regions = ["eastasia"] if use_prior else ["eastasia", "europe", "namerica"]
        for region in regions:
            test = common.Region(a.data, "test", region)
            sigma = sigma_pixel if region == "eastasia" else (
                sigma_pixel.pow(2).mean((2, 3), keepdim=True).sqrt())
            w = test.w / test.w.mean()
            total = 0
            for i in range(len(test.raw)):
                crps = gaussian_crps(predict(test, i, c), sigma.clamp_min(1e-6),
                                     test.physical(np.array([i])))
                total = total + (crps * w).mean((2, 3))[0]
            out.setdefault(region, {})[det] = {"ensemble": ens,
                                               "gaussian_crps": (total / len(test.raw)).tolist()}
            print(region, det, out[region][det], flush=True)
    json.dump(out, open(f"{a.results}/dressing.json", "w"), indent=1)


if __name__ == "__main__":
    main()
