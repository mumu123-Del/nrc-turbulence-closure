import os
import tempfile
import unittest

import numpy as np
import torch

from wsr import st_assim as sa
from wsr import st_model as sm


def synthetic(path, S=60):
    rng = np.random.default_rng(0)
    inits = np.arange(0, 1440, 40)
    np.savez(path, ids=np.arange(S), lat=rng.uniform(30, 50, S), lon=rng.uniform(0, 30, S),
             elev=rng.uniform(0, 800, S), orog=rng.uniform(0, 800, S), lsm=rng.uniform(0, 1, S),
             obs=280 + rng.normal(0, 3, (1460, S)), ana=280 + rng.normal(0, 3, (1460, S)),
             fc=280 + rng.normal(0, 2, (len(inits), 2, 16, S)), inits=inits, leads=np.array([6, 24]))


class Fallback(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "s.npz")
            synthetic(path)
            sm.K = sa.K
            cls.D = sm.Data(path)
        sa.neighbour_geometry(cls.D)
        torch.manual_seed(0)
        cls.static = sm.Head(False, False)
        cls.model = sa.DAHead(cls.static, False)
        with torch.no_grad():  # arbitrary, strongly non-trivial network weights
            for p in cls.model.net.parameters():
                p.add_(torch.randn_like(p) * 0.3)

    def test_silent_network_gives_exactly_the_static_head(self):
        D = self.D
        idx = D.samples("test", np.flatnonzero(D.unseen))[:200]
        d0, bias = D.T["d0"].clone(), D.T["bias"].clone()
        D.T["d0"][:], D.T["bias"][:] = float("nan"), float("nan")
        try:
            a = sa.predict(D, self.model, idx)
            b = sm.predict(D, self.static, idx)
            torch.testing.assert_close(a, b, rtol=0, atol=0)
        finally:
            D.T["d0"][:], D.T["bias"][:] = d0, bias

    def test_estimate_finite_and_variance_in_unit_interval(self):
        D = self.D
        idx = D.samples("test", np.flatnonzero(D.unseen))[:64]
        est, var = self.model.oi(D, idx)
        self.assertTrue(torch.isfinite(est).all())
        self.assertTrue(((var >= 0) & (var <= 1)).all())

    def test_far_neighbours_explain_nothing(self):
        D = self.D
        idx = D.samples("test", np.flatnonzero(D.unseen))[:64]
        dist = D.T["dist"].clone()
        D.T["dist"][:] = 15000.0
        try:
            _, var = self.model.oi(D, idx)
            self.assertLess(float(var.max()), 1e-6)
        finally:
            D.T["dist"][:] = dist

    def test_rank_order_is_preserved(self):
        D = self.D
        idx = D.samples("test", np.flatnonzero(D.unseen))[:64]
        raw, out = sm.members_of(D, idx), sa.predict(D, self.model, idx)
        torch.testing.assert_close(raw.argsort(1), out.argsort(1))


if __name__ == "__main__":
    unittest.main()
