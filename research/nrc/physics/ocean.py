"""Coupled ocean mixed layer and air-sea flux closure.

The atmosphere module is not enough: rapid intensification is controlled by
the upper-ocean heat content and the cold wake left behind the storm.  NRC
therefore carries a 1-D bulk mixed-layer model inside the storm-centred
domain (the only place where the ocean state matters for the eye dynamics)
with *learned* exchange coefficients, and closes the loop with a
potential-intensity diagnostic built on Carnot efficiency.

    PI ~ sqrt( (Ck/Cd) * eps_carnot * (CAPE_env - CAPE_outflow) )

which is the thermodynamic bound on the maximum tangential wind.  The model
head predicts the mixed-layer depth, SST and the cold-wake amplitude, and the
intensity head is *constrained* by the PI bound rather than being free to
take any value.
"""

from __future__ import annotations

from typing import Dict

from ..arraylib import xp, Parameters, to_numpy


def bulk_enthalpy_flux(sst_k, t_air, q_air, q_sst, u10, ck=1.2e-3, rho=1.15, L=2.5e6,
                       cp=1005.7):
    """Surface latent + sensible enthalpy flux  [W m^-2]."""
    import numpy as np

    sst = np.asarray(to_numpy(sst_k), dtype=float)
    ta = np.asarray(to_numpy(t_air), dtype=float)
    dq = np.maximum(to_numpy(q_sst) - to_numpy(q_air), 0.0)
    spd = np.maximum(to_numpy(u10), 0.5)
    sens = rho * cp * ck * spd * (sst - ta)
    lat = rho * L * ck * spd * dq
    return xp.asarray(sens + lat)


def momentum_flux(u10, v10, cd=2.0e-3, rho=1.15):
    import numpy as np

    spd = np.sqrt(to_numpy(u10) ** 2 + to_numpy(v10) ** 2 + 0.25)
    return xp.asarray(rho * cd * spd * to_numpy(u10)), xp.asarray(rho * cd * spd * to_numpy(v10))


class OceanMixedLayer:
    """1-D bulk mixed-layer model with learned exchange coefficients.

    State: SST (K), mixed-layer depth h (m), sub-layer temperature T_sub (K).
    The storm's wind stress deepens the layer and entrains cold water; the
    entrainment rate uses a shear-driven Richardson closure consistent with
    the atmospheric closure (so the same learned stability function acts on
    both sides of the interface).
    """

    def __init__(self, params: Parameters | None = None):
        self.params = params if params is not None else Parameters()
        if not self.params.keys():
            self.params.register("log_cd", xp.asarray(-6.21))     # ~2e-3
            self.params.register("log_ck", xp.asarray(-6.73))     # ~1.2e-3
            self.params.register("log_entrain", xp.asarray(0.0))
            self.params.register("log_relax", xp.asarray(-1.0))

    def step(self, state: Dict, dt_s: float = 3600.0) -> Dict:
        import numpy as np

        cd = float(np.exp(float(to_numpy(self.params["log_cd"]))))
        ck = float(np.exp(float(to_numpy(self.params["log_ck"]))))
        entrain = float(np.exp(float(to_numpy(self.params["log_entrain"]))))
        relax = float(np.exp(float(to_numpy(self.params["log_relax"]))))

        sst = to_numpy(state["sst"])
        h = np.maximum(to_numpy(state["h_ml"]), 5.0)
        t_sub = to_numpy(state["t_sub"])
        u10 = to_numpy(state["u10"])
        v10 = to_numpy(state["v10"])
        t_air = to_numpy(state["t_air"])
        q_air = to_numpy(state["q_air"])

        spd = np.sqrt(u10 ** 2 + v10 ** 2 + 0.25)
        # shear-driven entrainment (Niiler-Kraus style, scaled by the closure)
        rich = np.clip(9.81 * 0.3e-3 * h / (np.maximum(spd, 0.5) ** 2 + 1e-6), 0.0, 50.0)
        dh = entrain * spd ** 3 * dt_s / (9.81 * np.maximum(h, 5.0)) / (1.0 + rich)
        h_new = np.clip(h + dh, 5.0, 250.0)

        # heat budget of the mixed layer
        q_sst = 0.622 * 6.112 * np.exp(17.67 * (sst - 273.15) / (sst - 273.15 + 243.5)) \
            / np.maximum(1013.0 - 0.378 * 6.112, 1.0)
        flux = to_numpy(bulk_enthalpy_flux(sst, t_air, q_air, q_sst, spd, ck=ck))
        heat_cap = 1025.0 * 4.2e3 * h_new
        d_sst = flux * dt_s / heat_cap
        # entrainment of the sub-layer water
        d_sst = d_sst - entrain * (sst - t_sub) * (h_new - h) / np.maximum(h_new, 5.0)
        sst_new = sst + d_sst - relax * 1e-3 * (h_new - h)
        return {
            "sst": xp.asarray(sst_new),
            "h_ml": xp.asarray(h_new),
            "t_sub": xp.asarray(t_sub),
            "q_flux": xp.asarray(flux),
            "tau": xp.asarray(1025.0 * 0.0 + 1.15 * cd * spd ** 2),
            "cd": cd,
            "ck": ck,
        }

    def potential_intensity(self, sst_k, t_outflow_k=200.0, cape_env=1800.0,
                            cape_outflow=1100.0):
        """Emanuel-style potential intensity bound  [m s^-1]."""
        import numpy as np

        sst = np.maximum(to_numpy(sst_k), 273.15)
        ck_cd = float(np.exp(float(to_numpy(self.params["log_ck"])))) / \
            float(np.exp(float(to_numpy(self.params["log_cd"]))))
        eps = np.clip((sst - float(t_outflow_k)) / sst, 0.0, 0.5)
        dcape = np.maximum(float(cape_env) - float(cape_outflow), 0.0)
        return xp.asarray(np.sqrt(ck_cd * eps * dcape * 2.0))


__all__ = ["OceanMixedLayer", "bulk_enthalpy_flux", "momentum_flux"]
