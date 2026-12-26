"""Analytic typhoon generator + observation simulator.

The CPU verification / calibration path needs a *truth* that is analytic,
physically structured and fully known.  This module builds a storm-centred
tropical cyclone with:

* a Rankine-like tangential wind with boundary-layer inflow and height decay,
* a warm core, a saturated moist-adiabatic eyewall, an eye subsidence,
* an eyewall updraft with an outward-tilting maximum (eyewall tilt),
* a rainwater field with a gamma raindrop-size distribution whose moments
  follow from the local rainwater content and updraft (so the DSD is *tied to*
  the dynamics, exactly as observations are),
* an aerosol field with a fine / coarse lognormal split, a land-side plume
  and a CCN-activation proxy,
* a coupled ocean mixed layer with a cold wake,

and evolves it through an eyewall replacement cycle (outer eyewall forms,
inner eyewall decays, RMW jumps outward) - the single hardest problem in
tropical-cyclone intensity prediction.

It then produces the *observation stack* through the forward radiance
operator of :mod:`nrc.physics.radiance` plus DSD / aerosol / Doppler-spectrum
observations.  The observations are what the model is trained against; they
are never used to overwrite the dynamics.
"""

from __future__ import annotations

from typing import Dict, List

from ..arraylib import xp, RNG, to_numpy
from ..config import NRCConfig
from ..coords import cylindrical_grid
from ..physics.radiance import RadianceOperator
from ..physics.microphysics import (dsd_from_moments, lognormal_number_pdf,
                                    kohler_critical_supersaturation)
from ..physics.ocean import OceanMixedLayer
from .spectral_stack import BAND_STACK


class SyntheticStorm:
    """Analytic typhoon with a full evolution scenario."""

    def __init__(self, cfg: NRCConfig, seed: int = 3, lat_deg: float = 18.0,
                 vmax_scale: float = 1.0, rmw_scale: float = 1.0,
                 phase: float = 0.0, aerosol_scale: float = 1.0):
        # storm-to-storm variability (defaults reproduce the reference storm)
        self.vmax_scale = vmax_scale
        self.rmw_scale = rmw_scale
        self.phase = phase
        self.aerosol_scale = aerosol_scale
        self.cfg = cfg
        self.rng = RNG(seed)
        self.lat = lat_deg
        self.r, self.theta, self.z = cylindrical_grid(cfg.grid)
        R, TH, Z = self._mesh()
        self.R, self.TH, self.Z = R, TH, Z
        self.p_hpa = _pressure(Z)
        self.ocean = OceanMixedLayer()

    # ------------------------------------------------------------------ mesh

    def _mesh(self):
        import numpy as np

        R, TH, Z = np.meshgrid(self.r, self.theta, self.z, indexing="ij")
        return R, TH, Z

    # ------------------------------------------------------------- scenario

    def scenario(self, t_index: int, n_frames: int = 6) -> Dict:
        """Storm state at ``t_index`` of an eyewall-replacement scenario.

        The scenario: intensification and eyewall contraction (frames 0-2),
        formation of an outer eyewall and decay of the inner one (3-4),
        re-intensification with a larger RMW (5).
        """
        import numpy as np

        frac = t_index / max(n_frames - 1, 1)
        vmax = 38.0 + 22.0 * np.sin(np.pi * min(frac * 1.2, 1.0))     # m/s
        rmw = 46.0 - 14.0 * np.clip(frac * 2.2, 0.0, 1.0) + 16.0 * np.clip(frac - 0.55, 0.0, 1.0) * 2.0
        vmax = vmax * self.vmax_scale
        rmw = rmw * self.rmw_scale
        rmw_outer = rmw * 2.1
        outer_amp = np.clip((frac - 0.5) * 2.4, 0.0, 1.0)
        eye_radius = rmw * 0.42

        R, TH, Z = self.R, self.TH, self.Z

        # ---------------- tangential wind (Rankine + outer eyewall) -------
        inner = np.exp(-((R - rmw) / (0.45 * rmw)) ** 2)
        outer = outer_amp * np.exp(-((R - rmw_outer) / (0.5 * rmw_outer)) ** 2)
        height_decay = 1.0 - 0.55 * (Z / self.cfg.grid.z_top_km) ** 1.3
        vt = vmax * (inner + outer) * height_decay
        # azimuthal wavenumber-1 asymmetry (shear / vortex Rossby waves)
        asym = 0.14 * vt * np.cos(TH - 0.7 - self.phase + 0.9 * frac * 2 * np.pi)
        vt = vt + asym

        # ---------------- boundary-layer inflow and eyewall updraft -------
        w_eye_ann = np.exp(-((R - rmw * (1.0 + 0.22 * Z / 24.0)) / (0.16 * rmw)) ** 2)
        w_outer_ann = outer_amp * np.exp(-((R - rmw_outer) / (0.2 * rmw_outer)) ** 2)
        w = 5.5 * np.sin(np.pi * np.clip(Z / 16.0, 0.02, 1.0)) * (w_eye_ann + 0.8 * w_outer_ann)
        w = w - 0.35 * np.exp(-(R / (eye_radius * 1.6)) ** 2) * np.clip(Z / 4.0, 0.0, 1.0)
        vr = -6.0 * np.exp(-((R - rmw * 0.75) / (0.5 * rmw)) ** 2) * (1.0 - Z / 20.0)
        vr = vr + 4.0 * np.exp(-((R - 2.4 * rmw) / (0.9 * rmw)) ** 2) * np.clip(Z - 8.0, 0.0, 4.0) / 4.0

        u = vr * np.cos(TH) - vt * np.sin(TH)
        v = vr * np.sin(TH) + vt * np.cos(TH)

        # ---------------- thermodynamics ---------------------------------
        warm_core = 9.0 * np.exp(-(R / (0.75 * rmw)) ** 2) * np.exp(-((Z - 6.0) / 11.0) ** 2)
        eye_subsidence = 2.6 * np.exp(-(R / eye_radius) ** 2) * np.exp(-((Z - 5.0) / 9.0) ** 2)
        moist_lapse = 6.4 + 3.4 * (w_eye_ann + w_outer_ann)          # moist adiabat
        T = 299.0 + warm_core + eye_subsidence - moist_lapse * Z
        T = np.maximum(T, 196.0)          # tropopause floor

        qv_sat = 0.622 * 6.112 * np.exp(17.67 * (T - 273.15) / (T - 273.15 + 243.5)) \
            / np.maximum(self.p_hpa - 0.378 * 6.112, 1.0)
        rh = 0.78 + 0.22 * (w_eye_ann + w_outer_ann) + 0.04 * np.cos(TH + 0.4)
        rh = np.clip(rh, 0.25, 1.0)
        qv = np.minimum(rh * qv_sat, 0.030)
        # dry air in the eye and in the environment
        qv = qv - 0.0025 * np.exp(-(R / (eye_radius * 1.3)) ** 2)
        qv = np.clip(qv, 1e-5, 0.035)

        qc = 0.9 * (w_eye_ann + 0.75 * w_outer_ann) * np.sin(np.pi * np.clip(Z / 14.0, 0.05, 1.0))
        qr = 3.2 * (w_eye_ann + 1.1 * w_outer_ann) * np.sin(np.pi * np.clip(Z / 12.0, 0.05, 1.0)) * 1e-3
        qi = 0.6 * (w_eye_ann + 0.5 * w_outer_ann) * np.exp(-((Z - 12.0) / 6.0) ** 2) * 1e-3

        # ---------------- microphysics (DSD tied to the dynamics) --------
        # Dm grows where the updraft is strong (collision growth) and where
        # the aerosol is polluted (more, smaller drops -> smaller Dm).
        dm = 0.9 + 1.5 * w_eye_ann + 0.8 * w_outer_ann - 0.25 * self.aerosol_index()
        dm = np.clip(dm, 0.35, 4.5)
        mu = np.clip(1.0 + 5.0 * w_eye_ann - 1.2 * qr * 1e3, -1.5, 6.0)
        w_g_m3 = qr * 1000.0 * np.exp(0.0 * Z)          # kg/kg -> g/m^3 approx
        n0, lam = dsd_from_moments(w_g_m3, dm, mu)
        n0w = 10.0 ** (3.2 + 1.4 * w_eye_ann - 0.6 * self.aerosol_index())

        # ---------------- ocean mixed layer ------------------------------
        sst = 302.0 - 1.3 * np.exp(-((R - 1.8 * rmw) / (1.1 * rmw)) ** 2) * frac
        h_ml = 55.0 + 25.0 * np.exp(-(R / (3.0 * rmw)) ** 2)

        # ---------------- turbulence truth -------------------------------
        tke_true = 0.4 + 9.0 * (w_eye_ann + 0.7 * w_outer_ann) \
            * np.clip(1.0 - np.abs(Z - 4.0) / 18.0, 0.15, 1.0)
        tke_true = tke_true + 0.25 * np.abs(vr) * np.exp(-Z / 3.0)

        return {
            "t_index": t_index, "frac": float(frac),
            "u": xp.asarray(u), "v": xp.asarray(v), "w": xp.asarray(w),
            "vt": xp.asarray(vt), "vr": xp.asarray(vr),
            "T": xp.asarray(T), "qv": xp.asarray(qv), "qc": xp.asarray(qc),
            "qr": xp.asarray(qr), "qi": xp.asarray(qi),
            "p": xp.asarray(self.p_hpa), "lwp": xp.asarray(qc * 8.0 + qr * 4.0),
            "tke": xp.asarray(tke_true),
            "rmw_km": float(rmw), "vmax": float(vmax), "eye_radius_km": float(eye_radius),
            "sst": xp.asarray(sst), "h_ml": xp.asarray(h_ml),
            "dsd_n0w": xp.asarray(n0w), "dsd_mu": xp.asarray(mu), "dsd_dm": xp.asarray(dm),
            "dsd_n0": n0, "dsd_lam": lam,
        }

    # ------------------------------------------------------------ aerosols

    def aerosol_index(self):
        """Pollution proxy in [0, 1]: a land-side plume advected around the
        storm (aerosol indirect effect on the DSD)."""
        import numpy as np

        R, TH, Z = self.R, self.TH, self.Z
        plume_dir = 2.4
        ang = (TH - plume_dir + np.pi) % (2 * np.pi) - np.pi
        plume = np.exp(-(ang / 0.9) ** 2) * np.exp(-((R - 180.0) / 90.0) ** 2)
        washout = np.exp(-R / 260.0)
        base = 0.25 + 0.75 * np.clip(plume - washout * 0.15, 0.0, 1.0)
        return np.clip(self.aerosol_scale * base * (1.0 - 0.25 * np.clip(Z / 24.0, 0.0, 1.0)), 0.0, 1.0)

    def aerosol_state(self):
        """Fine / coarse lognormal aerosol modes and CCN."""
        import numpy as np

        idx = self.aerosol_index()
        n_fine = 90.0 + 620.0 * idx                       # cm^-3
        n_coarse = 4.0 + 18.0 * idx
        r_fine = 0.10 + 0.05 * idx                        # um
        sigma_fine = 1.55 + 0.15 * idx
        # CCN activated at 0.6% supersaturation: the integral of the lognormal
        # fine mode over all radii whose Koehler critical supersaturation is
        # below the ambient value (fully vectorised, no Python loops)
        r_grid = np.linspace(0.01, 4.0, 160)
        sc = to_numpy(kohler_critical_supersaturation(r_grid * 1e3, kappa=0.35))
        mask = sc <= 0.006
        pdf_unit = to_numpy(lognormal_number_pdf(r_grid, xp.asarray(1.0),
                                                 xp.asarray(0.12), xp.asarray(1.6)))
        frac_unit = float(np.trapezoid(pdf_unit[mask], np.log(r_grid[mask])))
        ccn = n_fine * frac_unit + n_coarse * 0.02
        ext_532 = 1e-4 + 6e-4 * idx
        angstrom = 1.9 - 1.2 * idx
        return {
            "aer_fine_n": xp.asarray(n_fine), "aer_fine_r": xp.asarray(r_fine),
            "aer_sigma": xp.asarray(sigma_fine), "aer_coarse_n": xp.asarray(n_coarse),
            "ccn": xp.asarray(ccn), "aer_ext_532": xp.asarray(ext_532),
            "aer_ang": xp.asarray(angstrom), "aerosol_index": xp.asarray(idx),
        }

    # -------------------------------------------------------- observations

    def observe(self, state: Dict, noise: float = 1.0) -> Dict:
        """Simulate the full observation stack for a storm state.

        Radiance is produced by the forward operator (so the inverse problem
        is a genuine one), the DSD moments are the analytic truth plus noise,
        and the polar-orbiting channels are subsampled on a swath.
        """
        import numpy as np

        rng = self.rng
        p = state["p"]
        op = RadianceOperator(BAND_STACK)
        radiances = {}
        for b in BAND_STACK:
            bt = to_numpy(op.forward(state, b, p))
            bt = bt + rng.normal(bt.shape, scale=b["sigma_k"] * 0.25 * noise)
            radiances[b["name"]] = xp.asarray(bt)

        aer = self.aerosol_state()
        # Doppler spectrum width: a direct observation of the turbulence
        # (proportional to sqrt(tke) with a hydrometeor fall-speed spread)
        spectrum_width = 0.6 + 1.8 * np.sqrt(np.maximum(to_numpy(state["tke"]), 0.0)) \
            + 0.4 * to_numpy(state["qr"]) * 1e3 * 0.0
        spectrum_width = spectrum_width + rng.normal(spectrum_width.shape, scale=0.15 * noise)

        return {
            "radiances": radiances,
            "spectrum_width": xp.asarray(spectrum_width),
            "dsd_dm": xp.asarray(to_numpy(state["dsd_dm"])
                                 + rng.normal(state["dsd_dm"].shape, 0.08 * noise)),
            "dsd_n0w": xp.asarray(to_numpy(state["dsd_n0w"])
                                  * np.exp(rng.normal(state["dsd_n0w"].shape, 0.12 * noise))),
            "dsd_mu": xp.asarray(to_numpy(state["dsd_mu"])
                                 + rng.normal(state["dsd_mu"].shape, 0.25 * noise)),
            "aerosol": aer,
        }

    # ------------------------------------------------------------ dataset

    def window(self, t_index: int, n_frames: int = 6) -> Dict:
        """One training window: geostationary movie + current state + targets."""
        movie = [self.scenario(max(t_index - k, 0), n_frames) for k in range(3, -1, -1)]
        cur = self.scenario(t_index, n_frames)
        nxt = self.scenario(min(t_index + 1, n_frames - 1), n_frames)
        obs = self.observe(cur)
        obs_next = self.observe(nxt)
        return {"movie": movie, "current": cur, "next": nxt,
                "obs": obs, "obs_next": obs_next}


def _pressure(Z):
    import numpy as np

    return 1000.0 * np.exp(-Z / 7.5)


def build_dataset(cfg: NRCConfig, n_windows: int = 4, seed: int = 3) -> List[Dict]:
    storm = SyntheticStorm(cfg, seed=seed)
    return [storm.window(i, n_frames=n_windows + 2) for i in range(n_windows)]


__all__ = ["SyntheticStorm", "build_dataset"]
