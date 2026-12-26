"""Adam optimiser + coefficient-calibration training loop.

Two training modes, same code path:

``torch``
    ordinary autograd over every registered tensor (GPU, the research
    configuration).

``numpy``
    *coefficient calibration*: the closure coefficients and the head gates
    (24 scalars) are trained with a central-difference gradient and Adam.
    This is the mode that runs on a laptop and it is what the verification
    harness uses to prove that the framework actually learns from the
    multi-modal observations (the loss must go down, and the learned
    coefficients must stay inside their physical interpretation).

The reason this is possible at all is that NRC's physics is a *closed-form,
low-dimensional* closure.  A model whose physics is a deep network cannot be
calibrated on a CPU - which is precisely why nobody verifies the physics of
large AI weather models.
"""

from __future__ import annotations

from typing import Callable, Dict, List

import numpy as np

from ..arraylib import Parameters, to_numpy, finite_difference_gradient, xp
from ..config import NRCConfig
from ..model.nrc_model import NRCModel
from ..model.losses import nrc_loss
from ..physics.turbulence import NRCClosure, CLOSURE_COEFFICIENTS


class Adam:
    """Adam that works on both numpy arrays and torch tensors."""

    def __init__(self, params: Parameters, lr: float = 3e-2, betas=(0.9, 0.98),
                 weight_decay: float = 0.0):
        self.params = params
        self.lr = lr
        self.b1, self.b2 = betas
        self.wd = weight_decay
        self.m = {k: np.zeros_like(to_numpy(v)) for k, v in params.items()}
        self.v = {k: np.zeros_like(to_numpy(v)) for k, v in params.items()}
        self.t = 0

    def step(self, grads: Dict[str, "xp.ndarray"]):  # type: ignore[name-defined]
        self.t += 1
        for k, g in grads.items():
            if k not in self.m:
                continue
            gn = to_numpy(g)
            self.m[k] = self.b1 * self.m[k] + (1 - self.b1) * gn
            self.v[k] = self.b2 * self.v[k] + (1 - self.b2) * gn ** 2
            mh = self.m[k] / (1 - self.b1 ** self.t)
            vh = self.v[k] / (1 - self.b2 ** self.t)
            cur = to_numpy(self.params[k])
            new = cur - self.lr * mh / (np.sqrt(vh) + 1e-8)
            if self.wd:
                new = new - self.lr * self.wd * cur
            self.params[k] = xp.asarray(new)


def calibration_loss(model: NRCModel, closure: NRCClosure, windows: List[Dict]) -> float:
    """Mean multi-task loss over the calibration windows."""
    totals = []
    for w in windows:
        out = model.forward(w)
        total, _ = nrc_loss(model, closure, w, out)
        totals.append(total)
    return float(np.mean(totals))


def train_calibration(cfg: NRCConfig, windows: List[Dict], steps: int | None = None,
                      lr: float | None = None, log_every: int = 2) -> Dict:
    """Calibrate the closure coefficients + head gates against observations."""
    closure = NRCClosure(cfg.grid, cfg.physics, Parameters())
    model = NRCModel(cfg, closure, rng=None, params=closure.params)
    steps = steps if steps is not None else cfg.train.steps
    lr = lr if lr is not None else cfg.train.lr
    opt = Adam(closure.params, lr=lr, betas=cfg.train.betas)
    keys = model.trainable_keys()

    history = []
    loss0 = calibration_loss(model, closure, windows)
    history.append({"step": 0, "loss": loss0})
    for it in range(1, steps + 1):
        def fn() -> float:
            return calibration_loss(model, closure, windows)

        # one shared container: closure coefficients + head gates together
        grads = finite_difference_gradient(fn, closure.params, keys, eps=1e-3)
        opt.step(grads)
        if it % log_every == 0 or it == steps:
            history.append({"step": it, "loss": calibration_loss(model, closure, windows)})

    final = calibration_loss(model, closure, windows)
    return {
        "steps": steps,
        "lr": lr,
        "loss_initial": loss0,
        "loss_final": final,
        "loss_reduction_pct": 100.0 * (loss0 - final) / max(abs(loss0), 1e-12),
        "history": history,
        "coefficients": {k: closure.coeff(k) for k in CLOSURE_COEFFICIENTS},
        "n_trainable": len(keys),
    }


__all__ = ["Adam", "train_calibration", "calibration_loss"]
