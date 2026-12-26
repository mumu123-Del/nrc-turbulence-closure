"""Backend-agnostic array layer for NRC (Neural Residual-turbulence Closure).

The framework is written against a minimal "numpy-like" surface so that the
*same* scientific code can run in two modes:

* ``NRC_BACKEND=numpy`` (default) -- CPU verification / inference / closure
  calibration.  Everything (forward model, multi-task loss, gradient checks)
  is executable on a laptop.  This is the mode used by the CI verification
  harness in ``research/scripts/verify.py``.
* ``NRC_BACKEND=torch`` -- the same modules are used for large-scale GPU
  training.  Ops used in the model are restricted to the subset that both
  numpy and PyTorch implement identically (``matmul``, ``einsum``,
  broadcasting, ``tanh``/``exp``/``sigmoid``/``softplus``, ...).

This is deliberate: the physics closures, the microphysics, the radiative
forward operator and the loss suite are the *scientific core*.  They must be
executable without a GPU so that every claim about them can be checked with
an exact numeric test before a single GPU-hour is spent.
"""

from __future__ import annotations

import os
from typing import Callable, Sequence

_BACKEND_ENV = os.environ.get("NRC_BACKEND", "numpy").strip().lower()

try:  # pragma: no cover - numpy is the verification backend
    import numpy as _np
except Exception as _exc:  # pragma: no cover
    raise ImportError("NRC requires numpy for the verification backend") from _exc

if _BACKEND_ENV == "torch":  # pragma: no cover - GPU path
    try:
        import torch as _torch

        xp = _torch
        BACKEND = "torch"
    except Exception:
        xp = _np
        BACKEND = "numpy (torch requested but unavailable)"
else:
    xp = _np
    BACKEND = "numpy"

float32 = xp.float32 if BACKEND == "torch" else _np.float32
float64 = xp.float64 if BACKEND == "torch" else _np.float64

# ------------------------------------------------------------------ creation


def tensor(seq, dtype=None):
    if dtype is None:
        dtype = float64
    if BACKEND == "torch":  # pragma: no cover
        return xp.tensor(seq, dtype=dtype)
    return xp.asarray(seq, dtype=dtype)


def zeros(shape, dtype=None):
    return xp.zeros(tuple(shape), dtype=dtype or float64)


def ones(shape, dtype=None):
    return xp.ones(tuple(shape), dtype=dtype or float64)


def full(shape, value, dtype=None):
    return xp.full(tuple(shape), value, dtype=dtype or float64)


def asarray(obj, dtype=None):
    out = xp.asarray(obj)
    if dtype is not None:
        return out.astype(dtype)
    return out


def to_numpy(x):
    if BACKEND == "torch":  # pragma: no cover
        return x.detach().cpu().numpy()
    return _np.asarray(x)


# ------------------------------------------------------------------- helpers


def trapezoid(y, x, axis: int = -1):
    """Integration that exists in both backends (numpy>=2 dropped np.trapz)."""
    y = xp.asarray(y)
    x = xp.asarray(x)
    dx = xp.diff(x, axis=axis)
    y_lo = xp.take(y, indices=xp.arange(x.shape[axis] - 1), axis=axis) if False else None
    # manual slice-based trapezoid, backend agnostic
    slices_hi = [slice(None)] * y.ndim
    slices_lo = [slice(None)] * y.ndim
    slices_hi[axis] = slice(1, None)
    slices_lo[axis] = slice(None, -1)
    seg = 0.5 * (y[tuple(slices_hi)] + y[tuple(slices_lo)]) * dx
    return xp.sum(seg, axis=axis)


def softplus(x, beta: float = 1.0):
    return xp.logaddexp(xp.zeros_like(x), beta * x) / beta


def sigmoid(x):
    return 1.0 / (1.0 + xp.exp(-x))


def gelu(x):
    return 0.5 * x * (1.0 + xp.tanh(0.7978845608028654 * (x + 0.044715 * x**3)))


def softmax(x, axis: int = -1):
    shifted = x - xp.max(x, axis=axis, keepdims=True)
    ex = xp.exp(shifted)
    return ex / xp.sum(ex, axis=axis, keepdims=True)


def layernorm(x, axis: int = -1, eps: float = 1e-5):
    mu = xp.mean(x, axis=axis, keepdims=True)
    var = xp.var(x, axis=axis, keepdims=True)
    return (x - mu) / xp.sqrt(var + eps)


def clip(x, lo, hi):
    return xp.clip(x, lo, hi)


def eigh_sym(a):
    """Eigendecomposition of a symmetric matrix, backend agnostic."""
    if BACKEND == "torch":  # pragma: no cover
        vals, vecs = xp.linalg.eigh(a)
        return vals, vecs
    a_np = _np.asarray(a)
    if a_np.ndim == 2:
        vals, vecs = _np.linalg.eigh(a_np)
        return xp.asarray(vals), xp.asarray(vecs)
    out_v = []
    out_w = []
    for idx in _np.ndindex(a_np.shape[:-2]):
        vals, vecs = _np.linalg.eigh(a_np[idx])
        out_v.append(vals)
        out_w.append(vecs)
    return xp.asarray(_np.stack(out_v)), xp.asarray(_np.stack(out_w))


def finite(x) -> bool:
    arr = to_numpy(x)
    return bool(_np.isfinite(arr).all())


def norm(x) -> float:
    return float(_np.linalg.norm(to_numpy(x)))


# --------------------------------------------------------------------- RNG


class RNG:
    """Deterministic RNG that behaves the same in both backends."""

    def __init__(self, seed: int = 0):
        self.seed = int(seed)
        if BACKEND == "torch":  # pragma: no cover
            self._gen = xp.Generator()
            self._gen.manual_seed(self.seed)
        else:
            self._gen = _np.random.default_rng(self.seed)

    def normal(self, shape: Sequence[int], scale: float = 1.0):
        if BACKEND == "torch":  # pragma: no cover
            return self._gen.normal(0.0, scale, tuple(shape))
        return xp.asarray(self._gen.normal(0.0, scale, tuple(shape)))

    def uniform(self, shape: Sequence[int], lo: float = 0.0, hi: float = 1.0):
        if BACKEND == "torch":  # pragma: no cover
            return self._gen.uniform(lo, hi, tuple(shape))
        return xp.asarray(self._gen.uniform(lo, hi, tuple(shape)))


def init_gain(fan_in: int) -> float:
    """Xavier/Glorot style gain for tanh-ish blocks."""
    return float((1.0 / max(fan_in, 1)) ** 0.5)


# ------------------------------------------------------- parameter container


class Parameters:
    """A flat, dict-like container of learnable arrays.

    Keeping parameters in a plain mapping (instead of object attributes) lets
    the numpy backend do coefficient calibration with finite differences and
    the torch backend do ordinary autograd, while the *model* code stays
    identical.
    """

    def __init__(self):
        self._data: dict = {}

    def register(self, name: str, value):
        self._data[name] = value
        return value

    def keys(self):
        return list(self._data.keys())

    def __getitem__(self, name: str):
        return self._data[name]

    def __setitem__(self, name: str, value):
        self._data[name] = value

    def values(self):
        return list(self._data.values())

    def items(self):
        return list(self._data.items())

    def num_params(self) -> int:
        total = 0
        for v in self._data.values():
            total += int(to_numpy(v).size)
        return total

    def clone(self) -> "Parameters":
        new = Parameters()
        for k, v in self.items():
            new[k] = xp.asarray(to_numpy(v).copy())
        return new

    def flat(self):
        return _np.concatenate([to_numpy(v).reshape(-1) for v in self._data.values()])

    def unflat(self, vec: "xp.ndarray"):  # type: ignore[name-defined]
        vec = to_numpy(vec)
        out = Parameters()
        pos = 0
        for k, v in self.items():
            n = int(to_numpy(v).size)
            out[k] = xp.asarray(vec[pos : pos + n].reshape(to_numpy(v).shape))
            pos += n
        return out


def finite_difference_gradient(
    fn: Callable[[], xp.ndarray], params: Parameters, keys: Sequence[str], eps: float = 1e-4
) -> dict:
    """Central-difference gradients for selected parameters.

    Used by the numpy calibration loop (exact enough for the smooth, low
    dimensional closure coefficient vector).  With ``NRC_BACKEND=torch`` the
    training loop uses autograd instead and this function is only used by the
    verification harness as an independent cross-check.
    """
    grads: dict = {}
    for key in keys:
        base = to_numpy(params[key]).copy()
        flat = base.reshape(-1)
        g = _np.zeros_like(flat)
        for i in range(flat.size):
            if flat.size > 24:  # stochastic subsample for large tensors
                rng = _np.random.default_rng(1234 + i)
                idxs = rng.choice(flat.size, size=24, replace=False)
                if i not in set(idxs.tolist()):
                    continue
            orig = flat[i]
            flat[i] = orig + eps
            params[key] = xp.asarray(base.copy())
            f_hi = float(to_numpy(fn()))
            flat[i] = orig - eps
            params[key] = xp.asarray(base.copy())
            f_lo = float(to_numpy(fn()))
            flat[i] = orig
            g[i] = (f_hi - f_lo) / (2.0 * eps)
        params[key] = xp.asarray(base)
        grads[key] = xp.asarray(g.reshape(base.shape))
    return grads


__all__ = [
    "xp",
    "BACKEND",
    "tensor",
    "zeros",
    "ones",
    "full",
    "asarray",
    "to_numpy",
    "trapezoid",
    "softplus",
    "sigmoid",
    "gelu",
    "softmax",
    "layernorm",
    "clip",
    "eigh_sym",
    "finite",
    "norm",
    "RNG",
    "Parameters",
    "finite_difference_gradient",
    "float32",
    "float64",
]
