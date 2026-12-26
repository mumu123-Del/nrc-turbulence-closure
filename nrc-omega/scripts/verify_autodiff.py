"""Verify the tape-based autodiff against central finite differences.

Run: ``PYTHONPATH=.. python3 scripts/verify_autodiff.py``

Every op used by the observation operators and the models is exercised. A single
failure makes ``run_all.py`` abort: no downstream number is reported unless the
gradient engine is exact.
"""

from __future__ import annotations

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from nrc import autodiff as ad  # noqa: E402

RNG = np.random.default_rng(20261226)
FAILURES: list[str] = []
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def check(name: str, f, x0: np.ndarray, tol: float = 2e-6) -> None:
    """Compare autodiff gradient of scalar ``f`` at ``x0`` with central differences."""
    x = ad.Parameter(x0.copy())
    y = f(x)
    y.backward()
    ad_grad = x.grad.copy()

    num = np.zeros_like(x0)
    h = 1e-6 * np.maximum(1.0, np.abs(x0))
    it = np.nditer(x0, flags=["multi_index"])
    while not it.finished:
        i = it.multi_index
        e = np.zeros_like(x0)
        e[i] = h[i]
        num[i] = (float(np.sum(f(ad.Tensor(x0 + e)).data))
                  - float(np.sum(f(ad.Tensor(x0 - e)).data))) / (2 * h[i])
        it.iternext()

    denom = np.maximum(1e-8, np.abs(ad_grad) + np.abs(num))
    rel = float(np.max(np.abs(ad_grad - num) / denom))
    ok = rel < tol
    print(f"  {name:38s} max_rel={rel:9.3e} {'ok' if ok else 'FAIL'}")
    if not ok:
        FAILURES.append(name)


W1 = ad.Parameter(RNG.normal(size=(5, 7)) * 0.4)
B1 = ad.Parameter(np.linspace(-0.1, 0.1, 7))
W2 = ad.Parameter(RNG.normal(size=(7, 2)) * 0.4)


def mlp2(x: ad.Tensor) -> ad.Tensor:
    return (((x.matmul(W1) + B1).tanh()).matmul(W2)).square()


def main() -> int:
    print("verifying autodiff against central differences")
    n = 0
    check("add / broadcast bias",
          lambda x: ((x.matmul(ad.Parameter(np.ones((4, 3)))) + ad.Parameter(np.arange(3.0))).square()).sum(),
          RNG.normal(size=(5, 4))); n += 1
    check("mul / div",
          lambda x: (x * (x + 2.0) / (1.0 + x.square())).sum(),
          RNG.normal(size=(6,)) + 3.0); n += 1
    check("pow 3 / neg",
          lambda x: (x.pow(3.0) - 2.0 * (-x)).sum(), RNG.normal(size=(7,))); n += 1
    check("matmul 2-layer tanh", mlp2, RNG.normal(size=(3, 5))); n += 1
    check("exp / log",
          lambda x: (x.exp() + (1e-3 + x.square()).log()).sum(), RNG.normal(size=(4,)) * 0.7); n += 1
    check("sigmoid / relu",
          lambda x: (x.sigmoid().square() + x.relu()).sum(), RNG.normal(size=(8,))); n += 1
    check("sum(axis=1) / mean(keepdims)",
          lambda x: ((x.sum(axis=1) * 0.3).square() + x.mean(axis=0, keepdims=True).sum()).sum(),
          RNG.normal(size=(6, 4))); n += 1
    check("sum(axis=(0,1))",
          lambda x: (x.sum(axis=(0, 1)) * 1.7 + x.mean(axis=1, keepdims=True).square().sum()).sum(),
          RNG.normal(size=(3, 4, 2))); n += 1
    check("reshape / transpose",
          lambda x: (x.reshape(4, 6).transpose().mean()).sum(), RNG.normal(size=(6, 4))); n += 1

    print(f"  {n} ops checked, {len(FAILURES)} failure(s)")
    out = {"ops_checked": n, "failures": FAILURES, "ok": not FAILURES, "tolerance": 2e-6}
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
    path = os.path.join(ROOT, "results", "verify_autodiff.json")
    with open(path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"  wrote results/verify_autodiff.json")
    return 1 if FAILURES else 0


if __name__ == "__main__":
    raise SystemExit(main())
