"""Loading the downloaded arrays, normalisation statistics and batch assembly."""
import os

import numpy as np
import torch

from . import ops
from .data import OFFSET, SCALE

SCALE_T = torch.tensor(SCALE)[None, :, None, None]
OFFSET_T = torch.tensor(OFFSET)[None, :, None, None]


class Region:
    def __init__(self, root, split, name):
        s = np.load(f"{root}/static_{name}.npz")
        self.name, self.lat, self.lon = name, s["lat"], s["lon"]
        self.w = ops.area_weights(self.lat)
        self.static = ops.static_features(s["z"], s["lsm"], self.lat, self.w)
        self.z = torch.tensor(s["z"], dtype=torch.float32)
        path = f"{root}/{split}_{name}.npy"
        self.raw = np.load(path) if os.path.exists(path) else None
        self.times = np.load(f"{root}/{split}_times.npy") if self.raw is not None else None

    def physical(self, idx):
        return torch.from_numpy(self.raw[idx].astype(np.float32)) * SCALE_T + OFFSET_T


def compute_stats(region):
    """Normalisation from the training split only."""
    idx = np.arange(0, len(region.raw), 4)
    x = region.physical(idx)
    mean = x.mean((0, 2, 3), keepdim=True)
    std = (x - mean).pow(2).mean((0, 2, 3), keepdim=True).sqrt()
    n = (x - mean) / std
    res = n - ops.smooth_up(ops.coarsen(n, region.w))
    res_std = res.pow(2).mean((0, 2, 3), keepdim=True).sqrt()
    return {"mean": mean, "std": std, "res_std": res_std}


def normalise(x, st):
    return (x - st["mean"]) / st["std"]


def fit_prior(region, st, ridge=1.0, chunk=8):
    def batches():
        for i in range(0, len(region.raw), chunk):
            idx = np.arange(i, min(i + chunk, len(region.raw)))
            y = normalise(region.physical(idx), st)
            base = ops.smooth_up(ops.coarsen(y, region.w))
            X = ops.regression_features(base, region.times[idx])
            yield X, (y - base) / st["res_std"]
    return ops.fit_pixel_regression(batches(), ridge)


def full_batch(region, st, idx, coef=None):
    """Network inputs for full 192x288 fields."""
    y = normalise(region.physical(idx), st)
    B = len(y)
    coarse = ops.coarsen(y, region.w)
    base = ops.smooth_up(coarse)
    prior = torch.zeros_like(base)
    if coef is not None:
        prior = ops.apply_pixel_regression(coef, ops.regression_features(base, region.times[idx]))
    tf = ops.time_features(region.times[idx], region.lon).expand(-1, -1, y.shape[2], -1)
    w = region.w[None, None].expand(B, 1, -1, 1)
    static = region.static[None].expand(B, -1, -1, -1)
    return (coarse, base, static, tf, prior, w), y
