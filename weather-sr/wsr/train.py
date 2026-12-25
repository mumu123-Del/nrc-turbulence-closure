"""Train one variant. Resumable: rerunning the same command continues from the checkpoint.

    python -m wsr.train --data /tmp/wsr-data --name full --steps 3000
    python -m wsr.train --data /tmp/wsr-data --name ensemble --noise --init full --steps 1000
"""
import argparse
import json
import math
import os
import time

import numpy as np
import torch

from . import common, ops
from .model import Downscaler

PATCH = 96  # fine-grid training patch (16x16 coarse cells)


def sample_patches(region, st, coef, rng, batch):
    """Random coarse-aligned patches. Inputs are cut from the full-field quantities."""
    H, W = region.raw.shape[-2:]
    f = ops.FACTOR
    items, ys = [], []
    for _ in range(batch):
        n = int(rng.integers(len(region.raw)))
        i = int(rng.integers((H - PATCH) // f + 1)) * f
        j = int(rng.integers((W - PATCH) // f + 1)) * f
        sl, sc = slice(i, i + PATCH), slice(j, j + PATCH)
        y = common.normalise(torch.from_numpy(region.raw[n:n + 1, :, sl, sc].astype(np.float32))
                             * common.SCALE_T + common.OFFSET_T, st)
        w = region.w[sl]
        coarse = ops.coarsen(y, w)
        base = ops.smooth_up(coarse)
        t = region.times[n:n + 1]
        prior = torch.zeros_like(base)
        if coef is not None:
            prior = ops.apply_pixel_regression(coef[sl, sc], ops.regression_features(base, t))
        tf = ops.time_features(t, region.lon[sc]).expand(-1, -1, PATCH, -1)
        items.append((coarse, base, region.static[None, :, sl, sc], tf, prior, w[None, None]))
        ys.append(y)
    return tuple(torch.cat(a) for a in zip(*items)), torch.cat(ys)


def loss_fn(model, inputs, y, res_std, pointwise=False):
    if not model.noise:
        return ((model(*inputs, res_std) - y) / res_std).pow(2).mean()
    # fair two-member CRPS, evaluated pointwise and on 6x6 block-sums of the error
    a, b = model(*inputs, res_std), model(*inputs, res_std)

    def crps(a, b, y):
        return (0.5 * ((a - y).abs() + (b - y).abs()) - 0.5 * (a - b).abs()).mean()

    def pooled(x):
        return torch.nn.functional.avg_pool2d(x, 3)

    a, b, y = a / res_std, b / res_std, y / res_std
    if pointwise:  # the marginal-only objective of FGN
        return crps(a, b, y)
    return crps(a, b, y) + 0.5 * crps(pooled(a), pooled(b), pooled(y))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="data")
    p.add_argument("--runs", default="runs")
    p.add_argument("--name", required=True)
    p.add_argument("--steps", type=int, default=3000)
    p.add_argument("--batch", type=int, default=8)
    p.add_argument("--lr", type=float, default=2e-3)
    p.add_argument("--width", type=int, default=48)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--no-constrain", action="store_true")
    p.add_argument("--no-prior", action="store_true")
    p.add_argument("--no-dtr", action="store_true")
    p.add_argument("--noise", action="store_true")
    p.add_argument("--pointwise", action="store_true", help="pointwise CRPS only (FGN recipe)")
    p.add_argument("--smooth", action="store_true", help="smooth exact conservation layer")
    p.add_argument("--init", help="warm start from another run name")
    a = p.parse_args()

    torch.set_num_threads(a.threads)
    torch.manual_seed(a.seed)
    out = f"{a.runs}/{a.name}"
    os.makedirs(out, exist_ok=True)

    train = common.Region(a.data, "train", "eastasia")
    val = common.Region(a.data, "val", "eastasia")
    st = common.compute_stats(train)
    model = Downscaler(not a.no_constrain, not a.no_prior, not a.no_dtr, a.noise, a.width, smooth=a.smooth)
    coef = common.fit_prior(train, st) if model.prior else None
    if a.init:
        src = torch.load(a.init if a.init.endswith(".pt") else f"{a.runs}/{a.init}/model.pt", weights_only=False)
        print("warm start; new keys:", model.load_state_dict(src["model"], strict=False).missing_keys[:3])
    opt = torch.optim.AdamW(model.parameters(), lr=a.lr, weight_decay=0.01)
    start, history = 0, []
    if os.path.exists(f"{out}/resume.pt"):
        ck = torch.load(f"{out}/resume.pt", weights_only=False)
        model.load_state_dict(ck["model"])
        opt.load_state_dict(ck["opt"])
        start, history = ck["step"], ck["history"]

    val_idx = np.arange(0, len(val.raw), 6)
    t0 = time.time()
    model.train()
    for step in range(start, a.steps):
        rng = np.random.default_rng([a.seed, step])
        frac = step / a.steps
        lr = a.lr * min(1.0, (step + 1) / 100) * (0.5 * (1 + math.cos(math.pi * frac)) * 0.98 + 0.02)
        for g in opt.param_groups:
            g["lr"] = lr
        inputs, y = sample_patches(train, st, coef, rng, a.batch)
        loss = loss_fn(model, inputs, y, st["res_std"], a.pointwise)
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        if (step + 1) % 100 == 0 or step + 1 == a.steps:
            with torch.no_grad():
                errs = []
                for k in val_idx:
                    inputs, y = common.full_batch(val, st, np.array([k]), coef)
                    e = (model(*inputs, st["res_std"]) - y) / st["res_std"]
                    errs.append(e.pow(2).mean((2, 3)))
                v = torch.cat(errs).mean(0).sqrt().tolist()
            history.append({"step": step + 1, "train_loss": float(loss), "val_nrmse": v,
                            "seconds": round(time.time() - t0, 1)})
            print(f"{a.name} step {step+1} loss {float(loss):.4f} val "
                  + " ".join(f"{q:.3f}" for q in v) + f" t={time.time()-t0:.0f}s", flush=True)
            torch.save({"model": model.state_dict(), "opt": opt.state_dict(),
                        "step": step + 1, "history": history}, f"{out}/resume.pt")

    # inference checkpoint: weights + statistics (the prior is refit from data, or saved once)
    torch.save({"model": model.state_dict(), "config": model.config, "stats": st}, f"{out}/model.pt")
    json.dump({"args": vars(a), "config": model.config, "history": history,
               "parameters": sum(q.numel() for q in model.parameters())},
              open(f"{out}/log.json", "w"), indent=1)


if __name__ == "__main__":
    main()
