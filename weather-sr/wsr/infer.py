"""Super-resolve one ERA5 time with released weights.

    python -m wsr.infer --date 2021-07-20T00 --region europe --weights weights/ensemble_transfer.pt \
        --members 8 --out forecast.npz [--png case.png]

The 0.25 degree field is downloaded, block-averaged to 1.5 degrees (that is all the
model sees), super-resolved, and scored against the original. Use --coarse file.npz
with an array "coarse" (4,32,48) to run on your own 1.5 degree input instead.
"""
import argparse

import numpy as np
import torch

from . import common, ops
from .data import HEIGHT, VARS, WIDTH, fetch, grid, region_index, time_index
from .evaluate import load_model


def download(date, region):
    lat, lon = grid()
    rows, cols = region_index(lat, lon, region)
    idx = time_index(date)

    def field(v, key):
        f = np.frombuffer(fetch(f"{v}/{key}"), np.float32).reshape(721, 1440)
        return f[np.ix_(rows, cols)].copy()

    truth = np.stack([field(v, f"{idx}.0.0") for v in VARS])
    z = field("geopotential_at_surface", "0.0") / 9.80665
    lsm = field("land_sea_mask", "0.0")
    return truth, z, lsm, lat[rows], lon[cols], idx


def run(model, st, coarse, z, lsm, lat, lon, time_idx, members=1, coef=None):
    """coarse: (4,32,48) physical units -> (members,4,192,288) physical units."""
    w = ops.area_weights(lat)
    c = common.normalise(torch.as_tensor(coarse, dtype=torch.float32)[None], st)
    base = ops.smooth_up(c)
    static = ops.static_features(z, lsm, lat, w)[None]
    tf = ops.time_features([time_idx], lon).expand(-1, -1, HEIGHT, -1)
    prior = torch.zeros_like(base)
    if model.prior:
        if coef is None:
            raise SystemExit("this model needs --prior (only valid for the training region)")
        prior = ops.apply_pixel_regression(coef, ops.regression_features(base, [time_idx]))
    n = members if model.noise else 1
    inputs = [t.expand(n, *t.shape[1:]) for t in (c, base, static, tf, prior, w[None, None])]
    with torch.no_grad():
        return model(*inputs, st["res_std"]) * st["std"] + st["mean"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--date", default="2021-07-20T00")
    p.add_argument("--region", default="eastasia", choices=["eastasia", "europe", "namerica"])
    p.add_argument("--weights", default="weights/ensemble_transfer.pt")
    p.add_argument("--prior", help="prior_eastasia.npz, needed by prior models")
    p.add_argument("--coarse", help="npz with your own 1.5 degree input 'coarse'")
    p.add_argument("--members", type=int, default=8)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--out", default="prediction.npz")
    p.add_argument("--png")
    a = p.parse_args()
    torch.manual_seed(a.seed)
    model, st = load_model(a.weights)
    if model.prior and a.region != "eastasia":
        raise SystemExit("prior models are only valid for eastasia")
    coef = torch.from_numpy(np.load(a.prior)["coef"]) if a.prior else None
    truth, z, lsm, lat, lon, idx = download(a.date, a.region)
    w = ops.area_weights(lat)
    if a.coarse:
        coarse = np.load(a.coarse)["coarse"]
        assert coarse.shape == (4, HEIGHT // 6, WIDTH // 6)
        truth = None
    else:
        coarse = ops.coarsen(torch.from_numpy(truth)[None], w)[0].numpy()
    out = run(model, st, coarse, z, lsm, lat, lon, idx, a.members, coef)
    np.savez_compressed(a.out, members=out.numpy(), lat=lat, lon=lon, variables=VARS)
    print("wrote", a.out, tuple(out.shape))
    if truth is not None:
        for i, v in enumerate(VARS):
            e = out.mean(0)[i].numpy() - truth[i]
            print(f"  {v}: RMSE {np.sqrt((e ** 2 * w.numpy()).mean() / w.mean().item()):.3f}")
    if a.png:
        plot(a.png, coarse, out.numpy(), truth, lat, lon)


def plot(path, coarse, members, truth, lat, lon):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    west = lon[0] - 360 if lon[0] > 180 else lon[0]
    ext = [west, west + 0.25 * (len(lon) - 1), lat[0], lat[-1]]
    rows = [(0, "2 m temperature (K)", "RdYlBu_r"), (1, "10 m u wind (m/s)", "PuOr_r")]
    fig, axes = plt.subplots(len(rows), 4, figsize=(18, 6.4), constrained_layout=True)
    for r, (v, label, cmap) in enumerate(rows):
        ref = truth[v] if truth is not None else members.mean(0)[v]
        lim = dict(vmin=np.percentile(ref, 1), vmax=np.percentile(ref, 99), cmap=cmap,
                   origin="lower", extent=ext, interpolation="nearest")
        panels = [("input 1.5 deg", coarse[v]), ("model member 0.25 deg", members[0, v])]
        if truth is not None:
            panels.append(("ERA5 truth 0.25 deg", truth[v]))
        for k, (title, f) in enumerate(panels):
            im = axes[r, k].imshow(f, **lim)
            axes[r, k].set_title(f"{title} | {label}", fontsize=9)
        fig.colorbar(im, ax=axes[r, :3], shrink=0.8)
        sp = members[:, v].std(0) if len(members) > 1 else np.zeros_like(ref)
        im = axes[r, 3].imshow(sp, origin="lower", extent=ext, cmap="magma")
        axes[r, 3].set_title("ensemble spread", fontsize=9)
        fig.colorbar(im, ax=axes[r, 3], shrink=0.8)
    fig.savefig(path, dpi=110)


if __name__ == "__main__":
    main()
