"""python -m unittest discover -s tests   (no data or network needed)"""
import unittest

import numpy as np
import torch

from wsr import ops
from wsr.evaluate import MEMBERS, Score
from wsr.model import Downscaler

LAT = np.linspace(10, 57.75, 48)
LON = np.linspace(70, 81.75, 48)


def inputs():
    w = ops.area_weights(LAT)
    coarse = torch.randn(2, 4, 8, 8)
    static = ops.static_features(np.random.rand(48, 48) * 3000, np.random.rand(48, 48), LAT, w)
    base = ops.smooth_up(coarse)
    tf = ops.time_features([5, 9], LON).expand(-1, -1, 48, -1)
    return (coarse, base, static[None].expand(2, -1, -1, -1), tf, torch.randn_like(base),
            w[None, None].expand(2, 1, -1, 1)), w


class CoreTests(unittest.TestCase):
    def test_projection_is_exact(self):
        w = ops.area_weights(LAT)
        y, c = torch.randn(2, 4, 48, 48, dtype=torch.float64), torch.randn(2, 4, 8, 8, dtype=torch.float64)
        out = ops.project(y, c, w.double())
        self.assertLess((ops.coarsen(out, w.double()) - c).abs().max().item(), 1e-10)

    def test_every_member_conserves_and_members_differ(self):
        torch.manual_seed(0)
        args, w = inputs()
        model = Downscaler(noise=True)
        torch.nn.init.normal_(model.head.weight, std=0.1)
        res_std = torch.full((1, 4, 1, 1), 0.2)
        a, b = model(*args, res_std), model(*args, res_std)
        self.assertLess((ops.coarsen(a, w) - args[0]).abs().max().item(), 1e-5)
        self.assertGreater((a - b).abs().max().item(), 1e-4)

    def test_unconstrained_model_is_not_forced(self):
        args, w = inputs()
        y = Downscaler(constrain=False, prior=False)(*args, torch.ones(1, 4, 1, 1))
        torch.testing.assert_close(y, args[1])  # zero-initialised head returns bicubic

    def test_pixel_regression_recovers_linear_law(self):
        X = torch.randn(400, 3, 4, 5)
        true = torch.randn(4, 5, 3, 2)
        Y = ops.apply_pixel_regression(true, X)
        got = ops.fit_pixel_regression([(X, Y)], ridge=1e-6)
        torch.testing.assert_close(got, true, atol=1e-4, rtol=1e-3)

    def test_fair_crps_matches_definition(self):
        torch.manual_seed(1)
        m, y = torch.randn(MEMBERS, 4, 48, 48), torch.randn(1, 4, 48, 48)
        s = Score(torch.ones(48, 1))
        s.add(m, y, ops.coarsen(y, torch.ones(48, 1)), torch.ones(48, 1))
        direct = (m - y).abs().mean(0) - (m[:, None] - m[None]).abs().sum((0, 1)) / (2 * MEMBERS * (MEMBERS - 1))
        torch.testing.assert_close(s.crps[0], direct.mean((1, 2))[...], atol=1e-5, rtol=1e-4)


class SmoothConservationTest(unittest.TestCase):
    def test_smooth_projection_is_exact_and_has_no_block_edges(self):
        torch.manual_seed(0)
        lat = np.arange(10, 58, 0.25)
        w = ops.area_weights(lat)
        smooth = ops.smooth_up(torch.randn(2, 4, 34, 50))[..., 6:-6, 6:-6]
        y = smooth[..., :192, :288]
        c = ops.coarsen(y, w) + torch.randn(2, 4, 32, 48)
        out = ops.project_smooth(y, c, w)
        self.assertLess(float((ops.coarsen(out, w) - c).abs().max()), 1e-4)
        block = ops.project(y, c, w, smooth_iters=0)
        self.assertLess(float(ops.edge_jump_ratio(out).mean()), float(ops.edge_jump_ratio(block).mean()))


if __name__ == "__main__":
    unittest.main()
