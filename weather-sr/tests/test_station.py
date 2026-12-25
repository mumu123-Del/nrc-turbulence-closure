"""Causality, leakage and coherence checks for the station head (synthetic data)."""
import argparse
import os
import tempfile
import unittest

import numpy as np
import torch

from wsr import st_model as m


def synthetic(path, S=300, seed=0):
    rng = np.random.default_rng(seed)
    lat, lon = rng.uniform(30, 60, S), rng.uniform(0, 40, S)
    elev, orog = rng.uniform(0, 800, S), rng.uniform(0, 800, S)
    t = np.arange(m.NT)
    ana = (285 + 5 * np.sin(t / 50))[:, None] + rng.normal(0, 1, (m.NT, S))
    offset = np.sin(np.radians(lat * 20))  # spatially smooth station bias
    obs = ana - m.LAPSE * (elev - orog) + offset + rng.normal(0, 0.3, (m.NT, S))
    inits = np.arange(0, m.NT - 20, 5)
    leads = np.array([6, 24, 72, 120])
    fc = np.stack([[ana[i + l // 6] + rng.normal(0, 1, (16, S)) for l in leads] for i in inits])
    np.savez(path, ids=np.arange(S), lat=lat, lon=lon, elev=elev, orog=orog, lsm=np.ones(S),
             obs=obs, ana=ana, fc=fc.astype(np.float32), inits=inits, leads=leads)


class StationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.TemporaryDirectory()
        cls.path = os.path.join(cls.dir.name, "s.npz")
        synthetic(cls.path)
        cls.D = m.Data(cls.path)

    @classmethod
    def tearDownClass(cls):
        cls.dir.cleanup()

    def test_no_future_observations_reach_the_inputs(self):
        z = dict(np.load(self.path))
        n = 200
        t0 = z["inits"][n]
        z["obs"] = z["obs"].copy()
        z["obs"][t0 + 1:] += 7  # perturb everything after init
        other = os.path.join(self.dir.name, "f.npz")
        np.savez(other, **z)
        E = m.Data(other)
        np.testing.assert_array_equal(E.d0[n], self.D.d0[n])
        np.testing.assert_array_equal(E.bias[n], self.D.bias[n])

    def test_refresh_uses_nothing_after_the_issue_time(self):
        z = dict(np.load(self.path))
        n = 200
        issue = z["inits"][n] + 2  # refresh = 12 h
        z["obs"] = z["obs"].copy()
        z["obs"][issue + 1:] += 7
        other = os.path.join(self.dir.name, "r.npz")
        np.savez(other, **z)
        A, B = m.Data(self.path, refresh=12), m.Data(other, refresh=12)
        np.testing.assert_array_equal(A.d0[n], B.d0[n])
        np.testing.assert_array_equal(A.bias[n][1:], B.bias[n][1:])  # leads > 12 h
        self.assertFalse((A.samples("test", A.train_st)[:, 1] == 0).any())

    def test_neighbours_are_training_stations_and_not_self(self):
        for s in range(self.D.S):
            self.assertFalse(self.D.unseen[self.D.nbr[s]].any())
            self.assertNotIn(s, self.D.nbr[s])

    def test_unseen_observations_do_not_change_unseen_inputs(self):
        idx = self.D.samples("test", np.flatnonzero(self.D.unseen))[:100]
        base, nb, _ = m.features(self.D, idx, True, False)
        z = dict(np.load(self.path))
        z["obs"] = z["obs"].copy()
        z["obs"][:, self.D.unseen] += 5
        other = os.path.join(self.dir.name, "u.npz")
        np.savez(other, **z)
        E = m.Data(other)
        base2, nb2, _ = m.features(E, idx, True, False)
        torch.testing.assert_close(base, base2)
        torch.testing.assert_close(nb, nb2)

    def test_time_splits_do_not_overlap(self):
        def valid(split):
            idx = self.D.samples(split, self.D.train_st).numpy()
            return self.D.inits[idx[:, 0]] + self.D.leads[idx[:, 1]] // 6, self.D.inits[idx[:, 0]]
        self.assertLess(valid("train")[0].max(), valid("val")[1].min())
        self.assertLess(valid("val")[0].max(), valid("test")[1].min())

    def test_rank_structure_preserved(self):
        x = torch.randn(64, 16)
        y = m.apply_head(x, torch.randn(64), torch.rand(64) + 0.1, torch.rand(64))
        torch.testing.assert_close(x.argsort(1), y.argsort(1))

    def test_fair_crps_matches_pairwise_definition(self):
        x, y = torch.randn(10, 16), torch.randn(10)
        slow = (x - y[:, None]).abs().mean(1) - (x[:, :, None] - x[:, None, :]).abs().sum((1, 2)) / (2 * 16 * 15)
        torch.testing.assert_close(m.fair_crps(x, y), slow)

    def test_neighbour_observations_help_on_spatially_correlated_bias(self):
        geo = m.train(self.D, False, False, steps=500, batch=256)
        obs = m.train(self.D, True, False, steps=500, batch=256)
        te = self.D.samples("test", np.flatnonzero(self.D.unseen))
        y = m.target_of(self.D, te)
        self.assertLess(m.fair_crps(m.predict(self.D, obs, te), y).mean(),
                        m.fair_crps(m.predict(self.D, geo, te), y).mean() * 1.02)

    def test_thinning_only_removes_neighbours_inside_the_radius(self):
        idx = self.D.samples("test", np.flatnonzero(self.D.unseen))[:64]
        _, nb, _ = m.features(self.D, idx, True, False)
        out = m.thin_network(nb, p=1.0, lo=2999.0, hi=3000.0)
        self.assertEqual(float(out[..., :4].abs().sum()), 0.0)
        torch.testing.assert_close(m.thin_network(nb, p=0.0), nb)

    def test_full_evaluation_runs(self):
        args = argparse.Namespace(seeds=1, steps=500, weights="")
        res = m.evaluate(self.D, args, ["geo", "oceq"], np.flatnonzero(self.D.unseen))
        self.assertIn("linear_nbr", res["scores"])
        self.assertIn("oceq_vs_geo", res["reduction_vs_wn2_lapse"])


if __name__ == "__main__":
    unittest.main()
