"""Plane-sweep stereo between two geostationary imagers.

For every trial height h both images are reprojected onto the surface at height h. A cloud top at
height h* lines up in the two views only when h == h*; the windowed normalised cross-correlation
(NCC) is maximised over h, with parabolic sub-level refinement.
"""
import numpy as np
from scipy.ndimage import uniform_filter

# Frozen after tuning on the development time only (2026-12-01 00:00): only min_ncc changed, 0.6 -> 0.8.
PARAMS = dict(res=0.02, window=11, h_min=-1.0, h_max=19.0, h_step=0.5,
              min_ncc=0.8, min_std=0.6, min_margin=0.05)


def grid(lat_range, lon_range, res):
    lat = np.arange(lat_range[1], lat_range[0] - 1e-9, -res, dtype=np.float64)
    lon = np.arange(lon_range[0], lon_range[1] + 1e-9, res, dtype=np.float64)
    return np.meshgrid(lat, lon, indexing="ij")


def _moments(img, w):
    img = np.where(np.isfinite(img), img, 0).astype(np.float32)
    m = uniform_filter(img, w)
    v = np.maximum(uniform_filter(img * img, w) - m * m, 0)
    return img, m, v


def stereo(a, b, lat, lon, p=PARAMS):
    hs = np.arange(p["h_min"], p["h_max"] + 1e-9, p["h_step"])
    w = p["window"]
    cost = np.empty((len(hs),) + lat.shape, np.float32)
    std0 = None
    for i, h in enumerate(hs):
        ia, ma, va = _moments(a.sample(lat, lon, h), w)
        ib, mb, vb = _moments(b.sample(lat, lon, h), w)
        cov = uniform_filter(ia * ib, w) - ma * mb
        cost[i] = cov / np.sqrt(va * vb + 1e-3)
        if std0 is None:
            std0 = np.sqrt(np.minimum(va, vb))
    k = cost.argmax(0)
    best = np.take_along_axis(cost, k[None], 0)[0]
    km, kp = np.clip(k - 1, 0, len(hs) - 1), np.clip(k + 1, 0, len(hs) - 1)
    ym = np.take_along_axis(cost, km[None], 0)[0]
    yp = np.take_along_axis(cost, kp[None], 0)[0]
    den = ym - 2 * best + yp
    off = np.where(den < -1e-6, 0.5 * (ym - yp) / np.minimum(den, -1e-6), 0.0)
    height = hs[k] + np.clip(off, -0.5, 0.5) * p["h_step"]
    # distinctness: best correlation versus the best one at least 3 km away
    gap = int(round(3.0 / p["h_step"]))
    other = np.full(lat.shape, -1.0, np.float32)
    for i in range(len(hs)):
        other = np.where(np.abs(k - i) >= gap, np.maximum(other, cost[i]), other)
    valid = ((best >= p["min_ncc"]) & (std0 >= p["min_std"]) & (best - other >= p["min_margin"])
             & (k > 0) & (k < len(hs) - 1))
    return height.astype(np.float32), best, valid
