"""Trainable increment forecaster (numpy, analytic backpropagation).

A pointwise MLP predicting the change from t to t+1 of
``u, v, w, T, qv, qr, tke, dsd_dm``.  Inputs are the current state, the last
observed tendency, the storm-centred position, the Doppler / DSD observations
at t and window-level context (movie, 24-band radiance means, microphysics).
Every weight is trained; nothing from t+1 is ever an input.
"""

from __future__ import annotations

from typing import Dict, List

import numpy as np

from ..arraylib import to_numpy
from ..coords import cylindrical_grid
from ..data.spectral_stack import BAND_STACK

OUTPUTS = ["u", "v", "w", "T", "qv", "qr", "tke", "dsd_dm"]
_STATE_IN = ["u", "v", "w", "T", "qv", "qc", "qr", "qi"]
_TEND_IN = ["u", "v", "w", "T", "qv", "qr"]


def base_fields(window: Dict) -> Dict[str, np.ndarray]:
    """Field each increment is added to (only information available at t)."""
    cur, obs = window["current"], window["obs"]
    base = {k: to_numpy(cur[k]) for k in _TEND_IN}
    sw = to_numpy(obs["spectrum_width"])
    base["tke"] = np.maximum((sw - 0.6) / 1.8, 0.0) ** 2
    base["dsd_dm"] = to_numpy(obs["dsd_dm"])
    return base


def features(window: Dict, grid) -> np.ndarray:
    cur, obs, movie = window["current"], window["obs"], window["movie"]
    prev = movie[-2]
    r, th, z = cylindrical_grid(grid)
    R, TH, Z = np.meshgrid(r, th, z, indexing="ij")
    s, c = np.sin(TH), np.cos(TH)

    cols = [to_numpy(cur[k]) for k in _STATE_IN]
    cols += [to_numpy(cur[k]) - to_numpy(prev[k]) for k in _TEND_IN]
    for st in (cur, prev):
        u, v = to_numpy(st["u"]), to_numpy(st["v"])
        cols += [-u * s + v * c, u * c + v * s]            # tangential, radial
    x = R / cur["rmw_km"]
    cols += [R / 100.0, x, np.exp(-((x - 1.0) / 0.3) ** 2), np.exp(-((x - 2.1) / 0.6) ** 2),
             Z / 24.0, s, c]
    cols += [to_numpy(obs["spectrum_width"]), to_numpy(obs["dsd_dm"])]

    # window statistics are area-weighted over a fixed 192 km disc so that they
    # mean the same thing on different meshes
    area = (r * np.gradient(r) * (r <= 192.0))[:, None] * np.ones((1, th.size))
    area = area / area.sum()

    def amean(a):
        a = to_numpy(a)
        if a.ndim == 3:
            a = a.mean(axis=2)
        return float(np.sum(area * a))

    def storm(st):
        return [st["rmw_km"], st["vmax"], st["eye_radius_km"],
                float(np.max(to_numpy(st["w"]))), float(np.max(to_numpy(st["T"]))),
                amean(st["qr"])]

    now, first = np.array(storm(cur)), np.array(storm(movie[0]))
    ctx = list(now) + list(now - first)
    ctx += [amean(obs["radiances"][b["name"]]) for b in BAND_STACK]
    dm = to_numpy(obs["dsd_dm"])
    ctx += [amean(dm), amean((dm - amean(dm)) ** 2) ** 0.5,
            float(np.log10(amean(obs["dsd_n0w"]) + 1.0)), amean(obs["dsd_mu"]),
            amean(obs["spectrum_width"]), amean(obs["aerosol"]["ccn"])]
    point = np.stack(cols, axis=-1).reshape(R.size, -1)
    ctx = np.broadcast_to(np.asarray(ctx), (R.size, len(ctx)))
    return np.concatenate([point, ctx], axis=1).astype(np.float32)


def targets(window: Dict) -> np.ndarray:
    base, nxt = base_fields(window), window["next"]
    return np.stack([(to_numpy(nxt[k]) - base[k]).ravel() for k in OUTPUTS],
                    axis=1).astype(np.float32)


def init_weights(n_in: int, hidden: int, seed: int) -> Dict[str, np.ndarray]:
    rng = np.random.default_rng(seed)
    sizes = [n_in, hidden, hidden, len(OUTPUTS)]
    w = {}
    for i, (a, b) in enumerate(zip(sizes[:-1], sizes[1:]), 1):
        w[f"W{i}"] = (rng.normal(0, a ** -0.5, (a, b))).astype(np.float32)
        w[f"b{i}"] = np.zeros(b, np.float32)
    w["W3"] *= 0.1
    return w


def mlp(w: Dict, x: np.ndarray):
    h1 = np.tanh(x @ w["W1"] + w["b1"])
    h2 = np.tanh(h1 @ w["W2"] + w["b2"])
    return h2 @ w["W3"] + w["b3"], (x, h1, h2)


def loss_and_grad(w: Dict, x: np.ndarray, y: np.ndarray):
    out, (x, h1, h2) = mlp(w, x)
    err = out - y
    d3 = 2.0 * err / err.size
    g = {"W3": h2.T @ d3, "b3": d3.sum(0)}
    d2 = (d3 @ w["W3"].T) * (1.0 - h2 ** 2)
    g.update(W2=h1.T @ d2, b2=d2.sum(0))
    d1 = (d2 @ w["W2"].T) * (1.0 - h1 ** 2)
    g.update(W1=x.T @ d1, b1=d1.sum(0))
    return float(np.mean(err ** 2)), g


def merge_weights(members: List[Dict]) -> Dict[str, np.ndarray]:
    """Parameter average.  Only meaningful for members fine-tuned from one
    shared checkpoint with identical architecture and normalisation."""
    for m in members[1:]:
        if m.keys() != members[0].keys() or any(m[k].shape != members[0][k].shape for k in m):
            raise ValueError("members have different architectures")
        for k in ("x_mean", "x_std", "y_std"):
            if not np.array_equal(m[k], members[0][k]):
                raise ValueError("members have different normalisation")
    return {k: (members[0][k] if k in ("x_mean", "x_std", "y_std")
                else np.mean([m[k] for m in members], axis=0).astype(np.float32))
            for k in members[0]}


def save_checkpoint(path: str, ckpt: Dict) -> None:
    np.savez_compressed(path, **ckpt)


def load_checkpoint(path: str) -> Dict[str, np.ndarray]:
    with np.load(path, allow_pickle=False) as f:
        return {k: f[k] for k in f.files}


def predict_increments(ckpt: Dict, x: np.ndarray) -> np.ndarray:
    xn = (x - ckpt["x_mean"]) / ckpt["x_std"]
    return mlp(ckpt, xn)[0] * ckpt["y_std"]


def predict_fields(ckpt: Dict, window: Dict, grid) -> Dict[str, np.ndarray]:
    base = base_fields(window)
    inc = predict_increments(ckpt, features(window, grid))
    shape = base["u"].shape
    out = {k: base[k] + inc[:, i].reshape(shape) for i, k in enumerate(OUTPUTS)}
    for k in ("qv", "qr", "tke"):
        out[k] = np.maximum(out[k], 0.0)
    out["dsd_dm"] = np.clip(out["dsd_dm"], 0.2, 5.0)
    return out
