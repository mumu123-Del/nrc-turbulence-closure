"""Coarsening operator, conservation layer, physics features and the analytic prior."""
import numpy as np
import torch
import torch.nn.functional as F

FACTOR = 6  # 0.25 degree -> 1.5 degree


def area_weights(lat):
    """cos(latitude) weights with shape (H, 1) for latitudes in degrees."""
    return torch.cos(torch.deg2rad(torch.as_tensor(np.asarray(lat), dtype=torch.float32)))[:, None]


def coarsen(x, w):
    """Area-weighted block mean. x: (B,C,H,W); w: (H,1) or (B,1,H,1)."""
    w = w.expand(x.shape[0], 1, x.shape[2], x.shape[3])
    return F.avg_pool2d(x * w, FACTOR) / F.avg_pool2d(w, FACTOR)


def smooth_up(c):
    return F.interpolate(c, scale_factor=FACTOR, mode="bicubic", align_corners=False)


def project(y, c, w, smooth_iters=3):
    """Return a field whose block means equal c exactly (to float precision).

    Most of the mismatch is removed with smooth bicubic corrections so that no
    block edges appear; the last, tiny, piecewise-constant step makes it exact.
    """
    for _ in range(smooth_iters):
        y = y + smooth_up(c - coarsen(y, w))
    d = c - coarsen(y, w)
    return y + d.repeat_interleave(FACTOR, 2).repeat_interleave(FACTOR, 3)


def _axis_operator(n_fine, weights):
    """Interpolation U (fine x coarse) and (A U)^-1 along one axis."""
    n = n_fine // FACTOR
    eye = torch.eye(n, dtype=torch.float64)
    U = F.interpolate(eye[:, None, :, None], size=(n_fine, 1), mode="bicubic",
                      align_corners=False)[:, 0, :, 0].T
    A = torch.zeros(n, n_fine, dtype=torch.float64)
    for i in range(n):
        block = weights[i * FACTOR:(i + 1) * FACTOR]
        A[i, i * FACTOR:(i + 1) * FACTOR] = block / block.sum()
    return torch.linalg.inv(A @ U)


def project_smooth(y, c, w):
    """Smooth Exact Conservation (SEC): coarsen(result) == c with a C1-smooth correction.

    Solve (A U) d (A U)^T = c - A y for the coarse field d and add U d, where U is
    bicubic upsampling and A the area-weighted block mean. Area weights depend on
    latitude only, so A U factorises into two small 1-D matrices. Unlike a
    block-constant correction this leaves no jumps at coarse-cell edges.
    """
    w = w.expand(y.shape[0], 1, y.shape[2], 1).double()
    r = (c.double() - coarsen(y.double(), w))
    lon_inv = _axis_operator(y.shape[3], torch.ones(y.shape[3], dtype=torch.float64))
    if bool((w == w[:1]).all()):
        d = torch.einsum("ij,bcjk,lk->bcil", _axis_operator(y.shape[2], w[0, 0, :, 0]), r, lon_inv)
    else:  # training patches from different latitudes
        d = torch.stack([torch.einsum("ij,cjk,lk->cil", _axis_operator(y.shape[2], w[b, 0, :, 0]),
                                      r[b], lon_inv) for b in range(len(y))])
    return y + smooth_up(d.float())


def edge_jump_ratio(x):
    """Mean |neighbour difference| across coarse-cell edges / inside cells (1 = no grid texture)."""
    out = []
    for dim in (-1, -2):
        d = x.diff(dim=dim).abs().movedim(dim, -1)
        edge = torch.arange(d.shape[-1]) % FACTOR == FACTOR - 1
        out.append(d[..., edge].mean((-2, -1)) / d[..., ~edge].mean((-2, -1)))
    return (out[0] + out[1]) / 2


def static_features(z, lsm, lat, w):
    """Fine-grid static inputs (7,H,W). Only local, region-independent quantities."""
    z = torch.as_tensor(z, dtype=torch.float32)[None, None] / 1000.0  # km
    lsm = torch.as_tensor(lsm, dtype=torch.float32)[None, None]
    za = z - smooth_up(coarsen(z, w))
    la = lsm - smooth_up(coarsen(lsm, w))
    pad = F.pad(z, (1, 1, 1, 1), mode="replicate")
    dzdx = (pad[..., 1:-1, 2:] - pad[..., 1:-1, :-2]) / 2  # km per grid cell, eastward
    dzdy = (pad[..., 2:, 1:-1] - pad[..., :-2, 1:-1]) / 2  # northward
    latc = torch.as_tensor(np.asarray(lat), dtype=torch.float32)[None, None, :, None] / 90.0
    return torch.cat([z / 3, za, lsm, la, dzdx, dzdy, latc.expand_as(z)], 1)[0]


def time_features(times, lon):
    """(B,4,1,W): local solar time and day of year. times are 6 h indices since 1959-01-01."""
    t = torch.as_tensor(np.asarray(times), dtype=torch.float64)
    hour = (t % 4) * 6.0
    doy = (t / 4.0) % 365.2425
    lon = torch.as_tensor(np.asarray(lon), dtype=torch.float64)
    h = 2 * np.pi * (hour[:, None] + lon[None, :] / 15.0) / 24.0
    d = 2 * np.pi * doy / 365.2425
    B, W = h.shape
    out = torch.stack([torch.cos(h), torch.sin(h),
                       torch.cos(d)[:, None].expand(B, W),
                       torch.sin(d)[:, None].expand(B, W)], 1)
    return out[:, :, None, :].float()


def regression_features(base_n, times):
    """(B,12,H,W) predictors of the per-pixel linear prior."""
    B, _, H, W = base_n.shape
    msl = F.pad(base_n[:, 3:4], (3, 3, 3, 3), mode="replicate")
    gx = (msl[..., 3:-3, 6:] - msl[..., 3:-3, :-6]) * 4
    gy = (msl[..., 6:, 3:-3] - msl[..., :-6, 3:-3]) * 4
    t = torch.as_tensor(np.asarray(times), dtype=torch.float64)
    h = 2 * np.pi * (t % 4) / 4.0
    d = 2 * np.pi * ((t / 4.0) % 365.2425) / 365.2425
    g = torch.stack([torch.cos(h), torch.sin(h), torch.cos(2 * h),
                     torch.cos(d), torch.sin(d)], 1).float()[:, :, None, None].expand(B, 5, H, W)
    return torch.cat([torch.ones_like(gx), base_n, gx, gy, g], 1)


def fit_pixel_regression(batches, ridge=1.0):
    """Closed-form ridge regression at every pixel. batches yields (features, target)."""
    xtx = xty = None
    for X, Y in batches:
        a = torch.einsum("bphw,bqhw->hwpq", X, X).double()
        b = torch.einsum("bphw,bchw->hwpc", X, Y).double()
        xtx = a if xtx is None else xtx + a
        xty = b if xty is None else xty + b
    reg = ridge * torch.eye(xtx.shape[-1], dtype=torch.float64)
    reg[0, 0] = 1e-6
    return torch.linalg.solve(xtx + reg, xty).float()  # (H,W,P,C)


def apply_pixel_regression(coef, X):
    return torch.einsum("bphw,hwpc->bchw", X, coef)
