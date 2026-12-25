"""Dense Lucas-Kanade optical flow (coarse to fine) and semi-Lagrangian extrapolation."""
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates, zoom


def _warp(img, u, v):
    r, c = np.indices(img.shape, dtype=np.float32)
    return map_coordinates(img, [r - v, c - u], order=1, mode="nearest")


def flow(prev, now, levels=4, iters=4, sigma=8.0):
    """Displacement (u: columns, v: rows) in pixels per frame interval."""
    fill = np.nanmedian(now)
    prev, now = np.nan_to_num(prev, nan=fill).astype(np.float32), np.nan_to_num(now, nan=fill).astype(np.float32)
    u = v = None
    for lv in range(levels - 1, -1, -1):
        s = 1 / 2**lv
        a = zoom(gaussian_filter(prev, 2**lv / 2), s, order=1)
        b = zoom(gaussian_filter(now, 2**lv / 2), s, order=1)
        if u is None:
            u, v = np.zeros_like(a), np.zeros_like(a)
        else:
            fy, fx = a.shape[0] / u.shape[0], a.shape[1] / u.shape[1]
            u, v = zoom(u, (fy, fx), order=1) * fx, zoom(v, (fy, fx), order=1) * fy
        for _ in range(iters):
            w = _warp(a, u, v)
            gy, gx = np.gradient(0.5 * (w + b))
            gt = b - w
            g = lambda x: gaussian_filter(x, sigma)
            xx, yy, xy, xt, yt = g(gx * gx), g(gy * gy), g(gx * gy), g(gx * gt), g(gy * gt)
            xx, yy = xx + 0.05, yy + 0.05
            det = xx * yy - xy * xy
            u += np.clip(-(yy * xt - xy * yt) / det, -3, 3)
            v += np.clip(-(xx * yt - xy * xt) / det, -3, 3)
            u, v = gaussian_filter(u, 3), gaussian_filter(v, 3)
    return u, v


def advect(img, u, v, steps):
    """Backward semi-Lagrangian trajectories through a steady flow."""
    r, c = np.indices(img.shape, dtype=np.float32)
    y, x = r.copy(), c.copy()
    for _ in range(int(round(steps))):
        uu = map_coordinates(u, [y, x], order=1, mode="nearest")
        vv = map_coordinates(v, [y, x], order=1, mode="nearest")
        x -= uu
        y -= vv
    return map_coordinates(np.nan_to_num(img, nan=np.nanmedian(img)), [y, x], order=1, mode="nearest")
