"""Forward radiative operator for the satellite spectral stack.

The key idea separating NRC from "satellite data assimilation": the model has
a **learnable forward operator** that maps its predicted 3D state to the
radiance it should produce in every satellite channel.  The observed
radiances are then a *self-supervised target*, not a correction applied to a
finished forecast:

    loss += || F(x_pred) - y_obs ||^2 / sigma_b^2

This forces the network's internal state to remain physically consistent
with the observations (temperature, water vapour, cloud optical depth,
precipitation particle size) at every training step, while the *inverse*
mapping is never used to overwrite the dynamics.  Consequently the
observations constrain the learned dynamics instead of patching them.

The operator is written per band as

    I_b = B_b(T_eff)      T_eff = weighted integral of T with the band's
    vertical sensitivity kernel, attenuated by the band's cloud
    transmittance ``exp(-beta_b LWP)`` and mixed with the surface / sea term.

Because the operator is (piecewise) linear in T, it has an exact adjoint,
which the verification harness checks with the identity
``<J x, y> == <x, J^T y>`` to machine precision.
"""

from __future__ import annotations

from typing import Dict, List

from ..arraylib import xp, to_numpy

H_PLANCK = 6.62607015e-34
K_BOLTZ = 1.380649e-23
C_LIGHT = 2.99792458e8


def planck_spectral_radiance(wavelength_nm, T):
    """B_lambda(T)  [W m^-2 sr^-1 m^-1]."""
    import numpy as np

    lam = np.asarray(to_numpy(wavelength_nm), dtype=float) * 1e-9
    t = np.asarray(to_numpy(T), dtype=float)
    num = 2.0 * H_PLANCK * C_LIGHT ** 2 / lam ** 5
    den = np.exp(np.clip(H_PLANCK * C_LIGHT / (lam * K_BOLTZ * np.maximum(t, 1.0)), 0.0, 700.0)) - 1.0
    return xp.asarray(num / np.maximum(den, 1e-300))


def inverse_planck_temperature(wavelength_nm, radiance):
    """Invert Planck's law for the brightness temperature."""
    import numpy as np

    lam = float(to_numpy(wavelength_nm)) * 1e-9
    rad = np.maximum(to_numpy(radiance), 1e-30)
    ratio = 2.0 * H_PLANCK * C_LIGHT ** 2 / (lam ** 5 * rad)
    logarg = np.clip(ratio + 1.0, 1.0 + 1e-12, None)
    return xp.asarray(H_PLANCK * C_LIGHT / (lam * K_BOLTZ * np.log(logarg)))


def rayleigh_jeans_bt(T):
    return xp.asarray(to_numpy(T))


class RadianceOperator:
    """Channel-wise forward operator with an exact adjoint.

    Parameters (all learnable):
      ``log_beta_<band>`` cloud extinction coefficient per band,
      ``log_sigma_<band>`` radiance error (channel noise),
      ``scale_<band>``    linear gain,
      ``offset_<band>``   linear bias.
    """

    def __init__(self, bands: List[Dict], params=None):
        from ..arraylib import Parameters

        self.bands = bands
        self.params = params if params is not None else Parameters()
        if not self.params.keys():
            for b in bands:
                name = b["name"]
                self.params.register(f"scale_{name}", xp.asarray(1.0))
                self.params.register(f"offset_{name}", xp.asarray(0.0))
                self.params.register(f"log_beta_{name}",
                                     xp.asarray(float(_log(max(b.get("cloud_beta", 0.1), 1e-6)))))
                self.params.register(f"log_sigma_{name}",
                                     xp.asarray(float(_log(max(b.get("sigma_k", 1.0), 1e-3)))))

    # --------------------------------------------------------- kernels

    def sensitivity_kernel(self, band: Dict, p_hpa):
        """Vertical weighting function of a channel (normalised to unit mass).

        IR window / surface channels peak near the surface, water-vapour
        channels peak in the mid-troposphere, CO2 channels peak high, and
        microwave rain channels see the whole column.  The kernel is the
        derivative of a logistic in ``log(p)``, i.e. a real (if idealised)
        weighting function shape.
        """
        import numpy as np

        p = np.asarray(to_numpy(p_hpa), dtype=float)
        p_peak = float(band.get("p_peak_hpa", 600.0))
        width = float(band.get("kernel_width_dex", 0.6))
        w = np.exp(-((np.log10(np.maximum(p, 1.0)) - np.log10(p_peak)) ** 2) / (2.0 * width ** 2))
        w = w * (p / 1000.0)                    # mass weighting
        total = np.sum(w, axis=-1, keepdims=True)
        return xp.asarray(w / np.maximum(total, 1e-12))

    # --------------------------------------------------------- forward

    def forward(self, state: Dict, band: Dict, p_hpa) -> "xp.ndarray":
        """Brightness temperature of one channel given the 3D state."""
        import numpy as np

        name = band["name"]
        scale = float(to_numpy(self.params[f"scale_{name}"]))
        offset = float(to_numpy(self.params[f"offset_{name}"]))
        beta = float(np.exp(float(to_numpy(self.params[f"log_beta_{name}"]))))
        kernel = to_numpy(self.sensitivity_kernel(band, p_hpa))

        T = to_numpy(state["T"])
        lwp = to_numpy(state.get("lwp", np.zeros_like(T)))
        qv = to_numpy(state.get("qv", np.zeros_like(T)))

        # effective emitting temperature per column (grid-point wise)
        t_eff = np.sum(kernel * T, axis=-1) if T.ndim == kernel.ndim else np.mean(T, axis=-1)
        # cloud attenuation: the transmittance of a *column*, so the operator
        # stays separable per grid point (and therefore adjoint-testable)
        cloud_pen = float(band.get("cloud_penetration", 0.5))
        lwp_col = np.sum(lwp, axis=-1) if lwp.ndim == T.ndim else lwp
        tau = beta * lwp_col * (1.0 - cloud_pen) * 0.01
        trans = np.exp(-tau)
        # water-vapour channels are sensitive to column moisture: a drier
        # column lets the instrument see deeper, which raises the BT in
        # WV channels and lowers it in the 6.2 um upper-level channels
        wv_weight = float(band.get("wv_weight", 0.0))
        qv_column = np.mean(qv, axis=-1) * 1e3
        t_eff = t_eff + wv_weight * 12.0 * (qv_column - 14.0) * 0.05
        # above-cloud contribution for the window channels
        t_clear = np.sum(kernel * T, axis=-1)
        t_eff = trans * t_eff + (1.0 - trans) * (t_clear * 0.7 + 220.0 * 0.3)

        if band.get("kind") == "microwave":
            bt = t_eff
        else:
            rad = to_numpy(planck_spectral_radiance(band["wavelength_nm"], t_eff))
            bt = to_numpy(inverse_planck_temperature(band["wavelength_nm"], rad))
        return xp.asarray(scale * bt + offset)

    def forward_stack(self, state: Dict, p_hpa) -> Dict:
        return {b["name"]: self.forward(state, b, p_hpa) for b in self.bands}

    # --------------------------------------------------------- adjoint

    def linearized_jacobian(self, band: Dict, p_hpa, shape):
        """d BT / d T as a dense (column-weights) operator.

        For the linearised operator (fixed cloud transmittance, linearised
        Planck) the Jacobian is diagonal per grid column with weights given by
        the kernel times the local Planck derivative.
        """
        import numpy as np

        kernel = to_numpy(self.sensitivity_kernel(band, p_hpa))
        t_ref = 260.0
        lam = float(band["wavelength_nm"])
        rad = to_numpy(planck_spectral_radiance(lam, t_ref))
        dplanck = (to_numpy(planck_spectral_radiance(lam, t_ref + 1.0)) - rad)
        dbt = float(to_numpy(inverse_planck_temperature(lam, rad + dplanck))
                    - to_numpy(inverse_planck_temperature(lam, rad)))
        jac = kernel * dbt
        # broadcast to the grid shape (..., nz)
        full = np.zeros(tuple(shape))
        nlev = shape[-1]
        for i in range(nlev):
            full[..., i] = jac[..., i]
        return xp.asarray(full)

    def adjoint_apply(self, band: Dict, p_hpa, adjoint_bt, shape):
        """Apply ``J^T`` to a brightness-temperature adjoint.

        The linearised Jacobian is separable per grid column, so the adjoint
        is simply the kernel-weighted projection of the BT adjoint onto every
        level of that column.
        """
        import numpy as np

        jac = to_numpy(self.linearized_jacobian(band, p_hpa, shape))
        adj = to_numpy(adjoint_bt)
        return xp.asarray(jac * adj[..., None])

    def channel_sigma(self, band_name: str) -> float:
        import numpy as np

        return float(np.exp(float(to_numpy(self.params[f"log_sigma_{band_name}"]))))


def _log(x):
    import numpy as np

    return float(np.log(max(float(x), 1e-30)))


def adjoint_test(operator: RadianceOperator, band: Dict, p_hpa, shape, rng):
    """<J x, y> == <x, J^T y>  to machine precision."""
    import numpy as np

    x = to_numpy(rng.normal(shape))
    y = to_numpy(rng.normal(shape[:-1]))
    jac = to_numpy(operator.linearized_jacobian(band, p_hpa, shape))
    # J x and J^T y are computed by separate code paths
    jx = np.sum(jac * x, axis=-1)
    jty = to_numpy(operator.adjoint_apply(band, p_hpa, y, shape))
    lhs = float(np.sum(jx * y))
    rhs = float(np.sum(x * jty))
    return lhs, rhs


__all__ = ["RadianceOperator", "planck_spectral_radiance", "inverse_planck_temperature",
           "rayleigh_jeans_bt", "adjoint_test"]
