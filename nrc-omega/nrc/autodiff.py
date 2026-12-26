"""Reverse-mode automatic differentiation on NumPy (CPU, no framework dependency).

Why this exists
---------------
NRC-Omega trains models *through* differentiable observation operators (satellite
radiances, raindrop spectra, aerosol activation). That requires gradients of the
observation operators. On a machine that is only allowed to run verification and
inference there is no GPU and often no deep-learning framework, so the whole
training loop is built on this ~300-line tape. It is verified against central
finite differences in ``scripts/verify_autodiff.py`` and that check is part of
``run_all.py``; no downstream result is trusted unless it passes.

Design notes
------------
* ``Tensor`` keeps a parent list and a closure per operation. The graph is built
  eagerly, which is enough because every model here is a feed-forward stack.
* Broadcasting is supported (needed for bias addition) and removed in the
  backward pass with ``_unbroadcast``.
* Only the ops that appear in the framework are implemented. Nothing is a stub,
  but nothing speculative is implemented either.
"""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np

Array = np.ndarray


def _unbroadcast(grad: Array, shape: Sequence[int]) -> Array:
    """Sum ``grad`` so that it has exactly ``shape`` (inverse of broadcasting)."""
    g = np.asarray(grad)
    # remove leading axes that were broadcast from size 1 / absent
    while g.ndim > len(shape):
        g = g.sum(axis=0)
    for i, n in enumerate(shape):
        if n == 1 and g.shape[i] != 1:
            g = g.sum(axis=i, keepdims=True)
    return g.reshape(shape)


class Tensor:
    __slots__ = ("data", "grad", "requires_grad", "_backward", "_prev")

    def __init__(self, data, requires_grad: bool = False, _prev: Iterable["Tensor"] = ()):
        self.data = np.asarray(data, dtype=np.float64)
        self.requires_grad = bool(requires_grad)
        self.grad: Array | None = None
        self._prev = tuple(p for p in _prev if p.requires_grad)
        self._backward = None

    # ---------------------------------------------------------------- helpers
    @property
    def shape(self) -> tuple[int, ...]:
        return self.data.shape

    def _acc(self, g: Array) -> None:
        if self.grad is None:
            self.grad = np.zeros_like(self.data)
        self.grad += _unbroadcast(g, self.data.shape)

    @staticmethod
    def _wrap(x) -> "Tensor":
        return x if isinstance(x, Tensor) else Tensor(x)

    # ------------------------------------------------------------- arithmetic
    def __add__(self, other):
        other = Tensor._wrap(other)
        out = Tensor(self.data + other.data, self.requires_grad or other.requires_grad,
                     (self, other))
        if out.requires_grad:
            def _bw():
                if self.requires_grad:
                    self._acc(out.grad)
                if other.requires_grad:
                    other._acc(out.grad)
            out._backward = _bw
        return out

    __radd__ = __add__

    def __mul__(self, other):
        other = Tensor._wrap(other)
        out = Tensor(self.data * other.data, self.requires_grad or other.requires_grad,
                     (self, other))
        if out.requires_grad:
            def _bw():
                if self.requires_grad:
                    self._acc(out.grad * other.data)
                if other.requires_grad:
                    other._acc(out.grad * self.data)
            out._backward = _bw
        return out

    __rmul__ = __mul__

    def __neg__(self):
        out = Tensor(-self.data, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(-out.grad)
        return out

    def __sub__(self, other):
        return self + (-Tensor._wrap(other))

    def __rsub__(self, other):
        return Tensor._wrap(other) + (-self)

    def __truediv__(self, other):
        other = Tensor._wrap(other)
        out = Tensor(self.data / other.data, self.requires_grad or other.requires_grad,
                     (self, other))
        if out.requires_grad:
            def _bw():
                if self.requires_grad:
                    self._acc(out.grad / other.data)
                if other.requires_grad:
                    other._acc(-out.grad * self.data / (other.data ** 2))
            out._backward = _bw
        return out

    def __rtruediv__(self, other):
        return Tensor._wrap(other) / self

    def pow(self, n: float):
        out = Tensor(self.data ** n, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * n * self.data ** (n - 1.0))
        return out

    __pow__ = pow

    def square(self):
        out = Tensor(self.data * self.data, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * 2.0 * self.data)
        return out

    # ------------------------------------------------------------ reductions
    def sum(self, axis=None, keepdims: bool = False):
        out = Tensor(self.data.sum(axis=axis, keepdims=keepdims), self.requires_grad, (self,))
        if out.requires_grad:
            axes = None
            if axis is not None and not keepdims:
                axes = axis if isinstance(axis, tuple) else (axis,)
                axes = tuple(a if a >= 0 else a + self.data.ndim for a in axes)

            def _bw():
                g = out.grad
                if axes is not None:
                    for a in sorted(axes):
                        g = np.expand_dims(g, a)
                self._acc(np.broadcast_to(g, self.data.shape).copy())
            out._backward = _bw
        return out

    def mean(self, axis=None, keepdims: bool = False):
        if axis is None:
            n = self.data.size
        else:
            axes = axis if isinstance(axis, tuple) else (axis,)
            n = 1
            for a in axes:
                n *= self.data.shape[a]
        return self.sum(axis=axis, keepdims=keepdims) * (1.0 / n)

    # ---------------------------------------------------------- elementwise
    def exp(self):
        out = Tensor(np.exp(self.data), self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * out.data)
        return out

    def log(self):
        out = Tensor(np.log(self.data), self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad / self.data)
        return out

    def tanh(self):
        v = np.tanh(self.data)
        out = Tensor(v, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * (1.0 - v * v))
        return out

    def sigmoid(self):
        v = 1.0 / (1.0 + np.exp(-self.data))
        out = Tensor(v, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * v * (1.0 - v))
        return out

    def relu(self):
        m = self.data > 0
        out = Tensor(np.where(m, self.data, 0.0), self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad * m)
        return out

    # ------------------------------------------------------------- linear op
    def matmul(self, other: "Tensor"):
        out = Tensor(self.data @ other.data, self.requires_grad or other.requires_grad,
                     (self, other))
        if out.requires_grad:
            def _bw():
                if self.requires_grad:
                    self._acc(out.grad @ other.data.T)
                if other.requires_grad:
                    other._acc(self.data.T @ out.grad)
            out._backward = _bw
        return out

    def reshape(self, *shape):
        out = Tensor(self.data.reshape(*shape), self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad.reshape(self.data.shape))
        return out

    def transpose(self):
        out = Tensor(self.data.T, self.requires_grad, (self,))
        if out.requires_grad:
            out._backward = lambda: self._acc(out.grad.T)
        return out

    # --------------------------------------------------------------- engine
    def backward(self) -> None:
        """Accumulate ``d(this)/d(leaf)`` into every ``requires_grad`` leaf."""
        # post-order DFS from the output, then reverse: consumers before producers
        topo: list[Tensor] = []
        visited: set[int] = set()
        stack: list[tuple[Tensor, int]] = [(self, 0)]
        while stack:
            node, i = stack.pop()
            if i < len(node._prev):
                stack.append((node, i + 1))
                child = node._prev[i]
                if id(child) not in visited:
                    visited.add(id(child))
                    stack.append((child, 0))
                continue
            topo.append(node)
        self.grad = np.ones_like(self.data)
        for node in reversed(topo):
            if node._backward is not None and node.grad is not None:
                node._backward()
            for p in node._prev:
                if p.grad is None:
                    p.grad = np.zeros_like(p.data)


class Parameter(Tensor):
    """A leaf tensor that a trainer updates."""

    def __init__(self, data, requires_grad: bool = True):
        super().__init__(data, requires_grad)


def linear(x: Tensor, w: Parameter, b: Parameter | None = None) -> Tensor:
    out = x.matmul(w)
    return out + b if b is not None else out


def params(*tensors: Tensor) -> list[Parameter]:
    """Collect every ``Parameter`` reachable from ``tensors`` (deduplicated)."""
    out: list[Parameter] = []
    seen: set[int] = set()
    stack = list(tensors)
    while stack:
        node = stack.pop()
        if id(node) in seen:
            continue
        seen.add(id(node))
        if isinstance(node, Parameter):
            out.append(node)
        stack.extend(node._prev)
    return out


class Adam:
    """Adam with decoupled weight decay and gradient clipping.

    Hand-rolled because the framework must run where no DL framework is installed.
    """

    def __init__(self, parameters: list[Parameter], lr: float = 3e-3,
                 betas: tuple[float, float] = (0.9, 0.99), eps: float = 1e-8,
                 weight_decay: float = 0.0, clip: float = 5.0):
        self.parameters = parameters
        self.lr, self.betas, self.eps = lr, betas, eps
        self.weight_decay, self.clip = weight_decay, clip
        self.m = [np.zeros_like(p.data) for p in parameters]
        self.v = [np.zeros_like(p.data) for p in parameters]
        self.t = 0

    def zero_grad(self) -> None:
        for p in self.parameters:
            p.grad = None

    def step(self) -> float:
        self.t += 1
        b1, b2 = self.betas
        gn = 0.0
        for i, p in enumerate(self.parameters):
            g = np.zeros_like(p.data) if p.grad is None else p.grad
            gn += float(np.sum(g * g))
            gn = np.sqrt(gn)
            if gn > self.clip and gn > 0:
                g = g * (self.clip / gn)
            self.m[i] = b1 * self.m[i] + (1 - b1) * g
            self.v[i] = b2 * self.v[i] + (1 - b2) * (g * g)
            mh = self.m[i] / (1 - b1 ** self.t)
            vh = self.v[i] / (1 - b2 ** self.t)
            step = self.lr * mh / (np.sqrt(vh) + self.eps)
            if self.weight_decay:
                step = step + self.lr * self.weight_decay * p.data
            p.data = p.data - step
        return gn

    def state_dict(self) -> dict:
        return {"t": self.t, "lr": self.lr,
                "m": [m.tolist() for m in self.m], "v": [v.tolist() for v in self.v]}


def mlp(in_dim: int, hidden: Sequence[int], out_dim: int, gain: float = 1.2):
    """Build an MLP: returns (weights, biases) lists of ``Parameter``."""
    dims = [in_dim, *hidden, out_dim]
    ws, bs = [], []
    for a, b in zip(dims[:-1], dims[1:]):
        w = Parameter(np.random.randn(a, b) * (gain / np.sqrt(a)))
        ws.append(w)
        bs.append(Parameter(np.zeros(b)))
    return ws, bs


def apply_mlp(x: Tensor, ws: list[Parameter], bs: list[Parameter],
              output_nonlinearity: str = "none") -> Tensor:
    h = x
    for w, b in zip(ws[:-1], bs[:-1]):
        h = (h.matmul(w) + b).tanh()
    h = h.matmul(ws[-1]) + bs[-1]
    if output_nonlinearity == "tanh":
        h = h.tanh()
    elif output_nonlinearity == "sigmoid":
        h = h.sigmoid()
    return h
