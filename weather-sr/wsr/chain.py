"""Coarse forecast core + conservative downscaler, compared with native 0.25 degree FGN.

Each FGN member is block-averaged to 1.5 degrees (36x fewer points) and then
super-resolved with one stochastic sample of our downscaler, which keeps the
block means exactly. Scored on the held-out FGN test period (Sep-Dec 2022).

    python -m wsr.chain --fgn /tmp/fgn --wsr /tmp/wsr-data --weights weights/ensemble_transfer.pt
"""
import argparse
import json

import numpy as np
import torch

from . import common, ops
from .calibrate import Data, bootstrap, score_fields, summarise
from .data import REGIONS, VARS
from .evaluate import load_model
from .fgn import LEADS


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fgn", default="/tmp/fgn")
    p.add_argument("--wsr", default="/tmp/wsr-data")
    p.add_argument("--weights", default="weights/ensemble_transfer.pt")
    p.add_argument("--out", default="results")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    model, st = load_model(a.weights)
    model.smooth = True

    result = {"weights": a.weights, "variables": VARS, "leads": LEADS, "truths": {}}
    for region in REGIONS:
        data = {t: Data(a.fgn, a.wsr, region, t) for t in ("era5", "t0")}
        d = data["era5"]
        cache = {}

        def bicubic(d, n, k):
            x = d.members(n, k)
            return ops.smooth_up(ops.coarsen(x, d.w))

        def downscaled(d, n, k):
            if (n, k) not in cache:
                torch.manual_seed(1000 * n + k)
                c = common.normalise(ops.coarsen(d.members(n, k), d.w), st)
                M = len(c)
                base = ops.smooth_up(c)
                H = base.shape[-2]
                tf = ops.time_features([d.time(n, k)], d.lon).expand(M, -1, H, -1)
                out = []
                for i in range(0, M, 4):
                    j = slice(i, i + 4)
                    m = len(c[j])
                    out.append(model(c[j], base[j], d.static[None].expand(m, -1, -1, -1), tf[j],
                                     torch.zeros_like(base[j]), d.w[None, None].expand(m, 1, -1, 1),
                                     st["res_std"]))
                cache[(n, k)] = torch.cat(out) * st["std"] + st["mean"]
            return cache[(n, k)]

        methods = {"native": lambda d, n, k: d.members(n, k), "coarse_bicubic": bicubic,
                   "coarse_downscaled": downscaled}
        for truth, dt in data.items():
            scores = {name: score_fields(dt, fn) for name, fn in methods.items()}
            shape = (-1, len(LEADS), 4)
            result["truths"].setdefault(truth, {})[region] = {
                "methods": {name: summarise(s) for name, s in scores.items()},
                "vs_native": {name: bootstrap(s["crps"].reshape(shape), scores["native"]["crps"].reshape(shape))
                              for name, s in scores.items() if name != "native"},
            }
            for name, s in scores.items():
                change = (s["crps"].mean(0) / scores["native"]["crps"].mean(0) - 1) * 100
                print(f"{region} {truth} {name:18s} " + " ".join(f"{c:+.1f}%" for c in change), flush=True)
    json.dump(result, open(f"{a.out}/chain.json", "w"), indent=1)


if __name__ == "__main__":
    main()
