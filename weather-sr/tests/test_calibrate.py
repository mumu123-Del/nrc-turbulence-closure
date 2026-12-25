"""Round-2 invariants (no data or network needed)."""
import unittest

import torch

from wsr import ops
from wsr.calibrate import Calibrator, features, fair_crps


class CalibrateTest(unittest.TestCase):
    def test_zero_initialised_calibrator_returns_raw_forecast(self):
        torch.manual_seed(0)
        members = torch.randn(8, 4, 48, 48)
        st = {"mean": torch.zeros(4), "std": torch.ones(4), "ref": torch.ones(3, 4)}
        static = torch.randn(7, 48, 48)
        lon = torch.linspace(70, 81.75, 48).numpy()
        delta, logs = Calibrator()(features(members, static, 100, lon, 1, st))
        self.assertEqual(float(delta.abs().max()), 0.0)
        self.assertEqual(float(logs.abs().max()), 0.0)

    def test_fair_crps_of_identical_members_is_absolute_error(self):
        x, y = torch.randn(1, 4, 12, 12), torch.randn(4, 12, 12)
        torch.testing.assert_close(fair_crps(x.expand(8, -1, -1, -1), y), (x[0] - y).abs())

    def test_edge_jump_ratio_detects_block_noise(self):
        blocks = torch.randn(1, 1, 8, 8).repeat_interleave(6, 2).repeat_interleave(6, 3)
        noisy = blocks + 0.01 * torch.randn_like(blocks)
        self.assertGreater(float(ops.edge_jump_ratio(noisy).mean()), 5)


if __name__ == "__main__":
    unittest.main()
