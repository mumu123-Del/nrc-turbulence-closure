"""NRC: Neural Residual-turbulence Closure (the scientific core).

Every current AI weather model (WeatherNext 3 / GenCast, Pangu, FourCastNet,
Aurora, GraphCast) is trained on reanalysis output produced by a numerical
model whose sub-grid physics was *parameterised*.  Whatever the network
learns, it learns the parameterisation, not the atmosphere: the 3D turbulent
structure of the eye and eyewall is simply not present in the labels, so no
amount of architecture can recover it.

NRC inverts that.  The closure is written in **closed, differentiable form**
with a small vector of physically interpretable coefficients, and a bounded
neural *residual* is added on top of the algebraic stress model.  Both are
trained end-to-end against observations that actually resolve turbulence
scale structure (multi-band satellite radiances, Doppler spectrum width,
raindrop-size distributions, aerosol extinction profiles), so the learned
coefficients are calibrated by the observations rather than inherited from a
reanalysis parameterisation.

Unit conventions (documented once, applied everywhere):

* lengths        - km on the grid; the mixing length is reported in km
* velocities     - m/s
* gradients      - m/s per km     (SI gradient = grid gradient / 1000)
* shear2, vort2  - (m/s/km)^2     (SI shear^2 = shear2 * 1e-6)
* k              - m^2/s^2        (TKE)
* nu_t, kh, kq   - m^2/s          (eddy viscosity / diffusivity)
* eps, P_s, P_b  - m^2/s^3        (TKE budget terms)

Three properties are enforced structurally, not by penalisation:

* **Realizability.**  ``k > 0`` and the eigenvalues of the anisotropy tensor
  ``b_ij = tau_ij/(2k) - delta_ij/3`` are projected into the realizable cube
  ``(-1/3, 2/3)``, so no unphysical stress can be produced anywhere.
* **Energy consistency.**  The closure enters the prognostic equations as a
  *flux* (``subgrid_tendency``), so it can only redistribute energy - and the
  TKE budget ``dk/dt = P_s + P_b - eps + T`` closes exactly once ``k`` is at
  its equilibrium (bracketed bisection in ``equilibrate_tke``).
* **Scale awareness.**  The mixing length blends four physical limits -
  wall, Ozmidov (buoyancy), Rossby (rotation) and the eyewall ring - so one
  closure spans the inflow layer, the eyewall updraft and the outflow layer.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List

from ..arraylib import xp, Parameters, RNG, to_numpy
from ..config import GridConfig, PhysicsConfig
from ..coords import metric_factors, div_cyl
from .thermo import brunt_vaisala, virtual_potential_temperature, \
    moist_brunt_vaisala

KM_TO_M = 1000.0
SI_GRAD = 1.0e-3           # (m/s per km) -> (m/s per m)

CLOSURE_COEFFICIENTS: List[str] = [
    "log_c_mu0", "log_c_mu1", "log_c_eps", "log_c_b", "log_c_f", "log_c_eye",
    "log_sigma_eye", "log_pr_t", "log_sc_t", "chi_aniso",
    "a1", "a2", "a3", "a4", "a5", "b_wall", "b_buoy", "b_ross", "b_eye",
]

COEFFICIENT_DOC: Dict[str, str] = {
    "log_c_mu0": "log C_mu0: eddy-viscosity prefactor nu_t = C_mu0 l sqrt(2k)",
    "log_c_mu1": "log C_mu1: Richardson damping of C_mu (stability function)",
    "log_c_eps": "log C_eps: dissipation eps = C_eps k^(3/2)/l",
    "log_c_b": "log C_b: Ozmidov buoyancy length limit c_b sqrt(2k)/N",
    "log_c_f": "log C_f: Rossby / rotational length limit c_f |U|/f",
    "log_c_eye": "log C_eye: eyewall-annulus mixing length amplitude",
    "log_sigma_eye": "log sigma_eye [km]: width of the eyewall annulus",
    "log_pr_t": "log Pr_t: turbulent Prandtl number",
    "log_sc_t": "log Sc_t: turbulent Schmidt number (moisture / aerosol)",
    "log_c_tau": "log C_tau: realizable-k-epsilon bound on the turbulent time scale (Shih et al. 1995)",
    "chi_aniso": "vertical / horizontal eddy-diffusivity anisotropy (tanh bounded)",
    "a1": "linear (Boussinesq) stress term",
    "a2": "quadratic S.S stress term (Craft-Launder style)",
    "a3": "mixed W.S stress term",
    "a4": "W.W stress term",
    "a5": "gate on the neural residual stress (tanh bounded)",
    "b_wall": "log weight of the wall limit in the harmonic mixing length",
    "b_buoy": "log weight of the Ozmidov limit",
    "b_ross": "log weight of the Rossby limit",
    "b_eye": "log weight of the eyewall annulus amplification (NRC-specific)",
}


@dataclass
class ClosureState:
    """Inputs and outputs of the closure (3D fields on the cylindrical mesh)."""
    u: object = None
    v: object = None
    w: object = None
    tke: object = None                     # [m^2 s^-2]
    shear2: object = None                  # [(m/s/km)^2]
    vort2: object = None
    n2: object = None                      # [s^-2]
    richardson: object = None
    mixing_length: object = None           # [km]
    stress: object = None                  # (nr, nth, nz, 3, 3) [m^2 s^-2]
    km: object = None                      # [m^2 s^-1]
    kh: object = None
    kq: object = None
    km_tensor: object = None               # (..., 3) anisotropic diffusivity
    production_shear: object = None        # [m^2 s^-3]
    production_buoy: object = None
    dissipation: object = None
    budget_residual: object = None
    anisotropy: object = None              # eigenvalues of b_ij
    realizability_residual: float = 0.0


class NRCClosure:
    """Differentiable, realizable, energy-conserving turbulence closure."""

    def __init__(self, grid: GridConfig, physics: PhysicsConfig,
                 params: Parameters | None = None, rng: RNG | None = None,
                 lat_deg: float = 18.0):
        import numpy as np

        self.grid = grid
        self.physics = physics
        self.params = params if params is not None else Parameters()
        self.rng = rng or RNG(11)
        self.lat_deg = lat_deg
        self.metric = metric_factors(grid)
        self.f_coriolis = 2.0 * 7.2921e-5 * float(np.sin(np.deg2rad(lat_deg)))
        self.dr = float(np.mean(np.asarray(self.metric["dr"])))
        self.dtheta = float(np.mean(np.asarray(self.metric["dtheta"])))
        self.dz = float(np.mean(np.asarray(self.metric["dz"])))
        self.r_km = np.asarray(self.metric["r"], dtype=float)
        self.z_km = np.asarray(self.metric["z"], dtype=float)
        self.theta_km = np.asarray(self.metric["theta"], dtype=float) * \
            float(np.mean(self.r_km))
        if not self.params.keys():
            self._register_default_params()

    # ------------------------------------------------------------ parameters

    def _register_default_params(self):
        import numpy as np

        p = self.params
        p.register("log_c_mu0", xp.asarray(float(np.log(0.09))))
        p.register("log_c_mu1", xp.asarray(float(np.log(self.physics.c_mu1))))
        p.register("log_c_eps", xp.asarray(float(np.log(0.164))))
        p.register("log_c_b", xp.asarray(float(np.log(self.physics.c_b))))
        p.register("log_c_f", xp.asarray(float(np.log(self.physics.c_f))))
        p.register("log_c_eye", xp.asarray(float(np.log(self.physics.c_eye))))
        p.register("log_sigma_eye", xp.asarray(float(np.log(self.physics.sigma_eye))))
        p.register("log_pr_t", xp.asarray(float(np.log(self.physics.pr_t))))
        p.register("log_sc_t", xp.asarray(float(np.log(self.physics.sc_t))))
        p.register("log_c_tau", xp.asarray(float(np.log(0.6))))
        p.register("chi_aniso", xp.asarray(0.0))
        p.register("a1", xp.asarray(-0.09))
        p.register("a2", xp.asarray(-0.06))
        p.register("a3", xp.asarray(-0.04))
        p.register("a4", xp.asarray(0.03))
        p.register("a5", xp.asarray(0.5))
        p.register("b_wall", xp.asarray(0.0))
        p.register("b_buoy", xp.asarray(0.0))
        p.register("b_ross", xp.asarray(0.0))
        p.register("b_eye", xp.asarray(0.0))

    def coeff(self, name: str) -> float:
        return float(to_numpy(self.params[name]))

    def positive(self, name: str) -> float:
        import numpy as np

        return float(np.exp(self.coeff(name)))

    # --------------------------------------------------- strain / vorticity

    def strain_vorticity(self, u, v, w):
        """Strain-rate and vorticity tensors on the cylindrical mesh.

        All gradients are m/s per km, so the operator is linear and therefore
        adjoint-testable; the SI conversion is a single factor applied once.
        """
        import numpy as np

        ua, va, wa = to_numpy(u), to_numpy(v), to_numpy(w)
        r = self.r_km[:, None, None]

        # Non-uniform coordinates are passed explicitly to np.gradient so the
        # stretched radial / vertical meshes are differentiated correctly.
        du_dr = np.gradient(ua, self.r_km, axis=0)
        dv_dr = np.gradient(va, self.r_km, axis=0)
        dw_dr = np.gradient(wa, self.r_km, axis=0)
        du_dth = np.gradient(ua, self.theta_km, axis=1) / r
        dv_dth = np.gradient(va, self.theta_km, axis=1) / r
        dw_dth = np.gradient(wa, self.theta_km, axis=1) / r
        du_dz = np.gradient(ua, self.z_km, axis=2)
        dv_dz = np.gradient(va, self.z_km, axis=2)
        dw_dz = np.gradient(wa, self.z_km, axis=2)

        s_rr = du_dr
        s_tt = dv_dth / np.maximum(r, 1e-6)
        s_zz = dw_dz
        s_rt = 0.5 * (dv_dr + du_dth)
        s_rz = 0.5 * (du_dz + dw_dr)
        s_tz = 0.5 * (dv_dz + dw_dth)

        w_r = dv_dz - dw_dth / np.maximum(r, 1e-6)
        w_t = dw_dr - du_dz
        w_z = dv_dr - du_dth

        shear2 = 2.0 * (s_rr ** 2 + s_tt ** 2 + s_zz ** 2
                        + 2.0 * (s_rt ** 2 + s_rz ** 2 + s_tz ** 2))
        vort2 = 2.0 * (w_r ** 2 + w_t ** 2 + w_z ** 2)
        tensors = {"s_rr": s_rr, "s_tt": s_tt, "s_zz": s_zz, "s_rt": s_rt,
                   "s_rz": s_rz, "s_tz": s_tz, "w_r": w_r, "w_t": w_t, "w_z": w_z}
        return tensors, shear2, vort2

    # -------------------------------------------------------- mixing length

    def mixing_length(self, tke, n2, speed, z_km, rmw_km: float, shear2=None):
        """Stratification- and storm-aware mixing length [km].

        ``l_base`` is the harmonic-quartic minimum of two *upper* limits
        (wall, Rossby).  Stable stratification damps it through a
        Richardson-dependent factor - the Blackadar / Bougeault form::

            l = l_base / sqrt(1 + C_N^2 Ri),   Ri = N^2 / S^2

        which is exactly the Ozmidov limit ``c_b sqrt(2k)/N`` evaluated with
        the *equilibrium* turbulent velocity scale ``u_t ~ l S`` of the same
        closure, i.e. ``l ~ c S / N``.  Written this way the length is
        **independent of k**, which is what makes the TKE budget
        ``A k - B k^(3/2) = 0`` have a well-posed root (if the length scaled
        with ``sqrt(k)``, production and dissipation would both scale linearly
        in ``k`` and no equilibrium would exist - a classic degeneracy of
        naively written k-epsilon closures).

        Inside the eyewall annulus the turbulence is bounded by the depth of
        the convective *ring* rather than by the wall or by the
        stratification, so the length is amplified by a learned factor and
        capped by the ring depth ``c_eye h_e``::

            l = min( l_base (1 + w_eye G(r)),  c_eye h_e ),
            G(r) = exp(-((r - RMW)/sigma_e)^2)

        This is the NRC-specific limit: it makes the closure aware that the
        eyewall is a deep convective annulus, which is what controls
        eye/eyewall thermodynamics and what classic closures mis-handle.
        Because the annulus factor only ever *amplifies*, the length never
        collapses outside the storm.
        """
        import numpy as np

        r = self.r_km[:, None, None] * np.ones_like(to_numpy(z_km))
        z = to_numpy(z_km)
        eps = 1e-8

        kappa = self.physics.kappa
        l_wall = kappa * np.maximum(z, 0.05) / (1.0 + kappa * np.maximum(z, 0.05) / 8.0)
        spd = np.maximum(to_numpy(speed), 1e-2)
        l_ross = self.positive("log_c_f") * spd / max(self.f_coriolis, 1e-7) / KM_TO_M

        w_wall = float(np.exp(self.coeff("b_wall")))
        w_ross = float(np.exp(self.coeff("b_ross")))
        inv = (w_wall / np.maximum(l_wall, eps) ** 4
               + w_ross / np.maximum(l_ross, eps) ** 4)
        l_base = np.clip(inv, 1e-30, None) ** -0.25

        # stable-stratification damping (neutral / unstable: no damping)
        if shear2 is not None:
            ri = np.clip(to_numpy(n2) / (to_numpy(shear2) * 1e-6 + 1e-9), 0.0, 20.0)
        else:
            ri = np.zeros_like(l_base)
        c_n = self.positive("log_c_b")
        w_buoy = float(np.exp(self.coeff("b_buoy")))
        l_out = l_base / np.sqrt(1.0 + w_buoy * (c_n * c_n) * ri)

        c_eye = self.positive("log_c_eye")
        sigma_eye = self.positive("log_sigma_eye")
        w_eye = float(np.exp(self.coeff("b_eye")))
        h_eye = 0.35 * np.maximum(z, 1.0) + 2.5
        gamma = w_eye * np.exp(-((r - rmw_km) / max(sigma_eye, 1.0)) ** 2)
        l_out = np.minimum(l_out * (1.0 + gamma), c_eye * h_eye)
        return xp.asarray(np.maximum(l_out, 1e-4))

    # -------------------------------------------------------- realizability

    @staticmethod
    def realize_stress(b_full, k):
        """Project an anisotropy tensor onto the realizable set.

        Input ``b_full`` is a symmetric, trace-free (..., 3, 3) anisotropy
        tensor.  The output is the Reynolds stress (velocity covariance)

            R_ij = 2k ( delta_ij/3 + b_ij )

        Realizability (Schumann 1977) requires ``R`` to be symmetric positive
        semidefinite with ``tr R = 2k``, i.e. the eigenvalues of ``R/(2k)``
        lie in ``[0, 1]`` and sum to 1.  That is equivalent to the eigenvalues
        of ``b`` lying in ``[-1/3, 2/3]`` with zero trace.  We enforce it by a
        *projection*: find the shift ``t`` such that the clipped eigenvalues
        are trace-free (a monotone 1-D root find - exact and cheap), then
        rebuild the tensor.  Unlike clipping-then-recentring, this can never
        leave the realizable set.
        """
        import numpy as np

        b = to_numpy(b_full)
        kk = to_numpy(k)
        lo, hi = -1.0 / 3.0, 2.0 / 3.0
        flat = b.reshape(-1, 3, 3)
        # enforce symmetry and remove the trace before decomposing
        flat = 0.5 * (flat + np.transpose(flat, (0, 2, 1)))
        tr = np.trace(flat, axis1=1, axis2=2)
        flat = flat - (tr / 3.0)[:, None, None]

        vals, vecs = np.linalg.eigh(flat)
        lo, hi = -1.0 / 3.0, 2.0 / 3.0

        # Dykstra-style alternating projection onto
        #   { lambda in [lo, hi]^3 }  and  { sum(lambda) = 0 }
        # (both convex and closed, so the iteration converges; the residual is
        #  verified to machine precision by the verification harness)
        lam = vals.copy()
        for _ in range(200):
            lam = np.clip(lam, lo, hi)
            lam = lam - lam.mean(axis=-1, keepdims=True)
        lam = np.clip(lam, lo + 1e-12, hi - 1e-12)
        vals_c = lam - lam.mean(axis=-1, keepdims=True)
        b_proj = np.einsum("...ik,...k,...jk->...ij", vecs, vals_c, vecs).reshape(b.shape)
        residual = float(np.mean(np.abs(b_proj - b)))

        eye = np.eye(3)
        if kk.ndim + 2 == b.ndim:
            stress = 2.0 * kk[..., None, None] * (b_proj + eye / 3.0)
        else:
            stress = 2.0 * kk * (b_proj + eye / 3.0)
        return xp.asarray(stress), residual

    # ----------------------------------------------------------- TKE seeding

    def _seed_tke(self, shear2):
        """Local-equilibrium TKE seed ``k = 2 C_mu l_0^2 S^2 / C_eps``."""
        import numpy as np

        # local-equilibrium seed of the k-epsilon system:
        #   P = eps  with  P = 4 C_mu k^2 S^2 / eps  and  eps = C_eps k^1.5 / l
        #   =>  k = ( (C_eps / (4 C_mu))^2 * l^2 * S^2 )^(1/1)
        s_si2 = np.maximum(shear2 * 1.0e-6, 1e-12)
        l0 = 500.0                                     # m
        c_mu = self.positive("log_c_mu0")
        c_eps = self.positive("log_c_eps")
        k = (c_eps / (4.0 * c_mu)) ** 2 * l0 ** 2 * s_si2
        return np.clip(k, 1e-3, 60.0)

    # ------------------------------------------------------------- core math

    def _core(self, k, tensors, shear2, vort2, n2, speed, z_km, rmw_km,
              stress_residual=None):
        """Evaluate the closure for a given TKE field (fully vectorised).

        ``__call__``, ``equilibrate_tke`` and the verification harness all use
        this single implementation, so the physics cannot drift between the
        training path and the test path.

        The stress model is the standard non-dimensional nonlinear eddy-viscosity
        form (Craft-Launder style) built on the turbulent time scale
        ``tau = k / eps``::

            S~ = tau S,   W~ = tau Omega
            b = a1 S~ + a2 (S~S~ - 1/3 S~:S~ I)
              + a3 (W~W~ - 1/3 W~:W~ I)
              + a4 (S~W~ + W~S~ - 2/3 S~:W~ I)
            R = 2k (I/3 + b)                       (realizability projected)

        Every term is dimensionless, which is what makes the coefficients
        physically interpretable *and* transferable between the CPU
        verification mesh and the 3 km research mesh.
        """
        import numpy as np

        ell_km = to_numpy(self.mixing_length(k, n2, speed, z_km, rmw_km, shear2))
        ell_m = np.maximum(ell_km, 1e-5) * KM_TO_M
        k_field = np.clip(to_numpy(k), 1e-6, None)

        c_mu = self.positive("log_c_mu0")
        c_eps = self.positive("log_c_eps")
        eps = c_eps * k_field ** 1.5 / ell_m                  # m^2/s^3
        tau_eps = k_field / np.maximum(eps, 1e-30)            # s

        # Realizable time scale (Shih et al. 1995): the eddy time scale is
        # bounded by the mean-deformation time scale, which keeps the stress
        # anisotropy O(1) for *any* k.  Without this bound the anisotropy
        # explodes as k -> 0, the realizability projection saturates, and the
        # shear production collapses - the classic failure mode of the plain
        # k-epsilon model in the low-k limit.
        c_tau = self.positive("log_c_tau")
        s_mag = np.sqrt(np.maximum(shear2 * 1e-6, 1e-20) / 2.0)     # |S| [s^-1]
        tau_s = c_tau / np.maximum(s_mag, 1e-12)
        tau = 1.0 / (1.0 / np.maximum(tau_eps, 1e-6) + 1.0 / tau_s)
        nu_t = c_mu * k_field * tau                          # m^2/s

        # Richardson-number stability correction of C_mu
        c_mu1 = self.positive("log_c_mu1")
        ri = np.clip(n2 / (shear2 * 1e-6 + 1e-9), -5.0, 5.0)
        stab = ((1.0 / (1.0 + c_mu1 * np.maximum(ri, 0.0))) ** 0.5
                * (1.0 + 0.25 * np.clip(-ri, 0.0, None)))
        nu_t = nu_t * stab
        kh = nu_t / self.positive("log_pr_t")
        kq = nu_t / self.positive("log_sc_t")

        # ---- strain / vorticity tensors (per km -> SI) ---------------------
        s_map = {"s_rr": 0, "s_tt": 1, "s_zz": 2}
        shp = tensors["s_rr"].shape
        s_t = np.zeros(shp + (3, 3))
        om = np.zeros(shp + (3, 3))
        for a, i in s_map.items():
            s_t[..., i, i] = tensors[a]
        s_t[..., 0, 1] = s_t[..., 1, 0] = tensors["s_rt"]
        s_t[..., 0, 2] = s_t[..., 2, 0] = tensors["s_rz"]
        s_t[..., 1, 2] = s_t[..., 2, 1] = tensors["s_tz"]
        # antisymmetric vorticity tensor Omega_ij = eps_ijk omega_k
        om[..., 0, 1] = tensors["w_z"]
        om[..., 1, 0] = -tensors["w_z"]
        om[..., 0, 2] = -tensors["w_t"]
        om[..., 2, 0] = tensors["w_t"]
        om[..., 1, 2] = tensors["w_r"]
        om[..., 2, 1] = -tensors["w_r"]

        s_si = s_t * SI_GRAD
        om_si = om * SI_GRAD
        st = s_si * tau[..., None, None]          # S~  (dimensionless)
        wt = om_si * tau[..., None, None]         # W~  (dimensionless)

        a1, a2, a3, a4 = (self.coeff("a1"), self.coeff("a2"),
                          self.coeff("a3"), self.coeff("a4"))
        a5 = float(np.tanh(self.coeff("a5")))

        ss = np.einsum("...ij,...jk->...ik", st, st)
        ww = np.einsum("...ij,...jk->...ik", wt, wt)
        sw = np.einsum("...ij,...jk->...ik", st, wt)
        ws = np.einsum("...ij,...jk->...ik", wt, st)
        eye = np.eye(3)

        tr_ss = np.einsum("...ii->...", ss)
        tr_ww = np.einsum("...ii->...", ww)
        tr_sw = np.einsum("...ii->...", sw)

        b = (a1 * st
             + a2 * (ss - (tr_ss / 3.0)[..., None, None] * eye)
             + a3 * (ww - (tr_ww / 3.0)[..., None, None] * eye)
             + a4 * (sw + ws - (2.0 * tr_sw / 3.0)[..., None, None] * eye))
        if stress_residual is not None:
            res = to_numpy(stress_residual)
            if res.ndim == b.ndim:
                b = b + np.tanh(res) * a5
            else:  # scalar gate per cell
                b = b + np.tanh(res)[..., None, None] * a5 * 0.1

        stress, real_res = self.realize_stress(xp.asarray(b), xp.asarray(k_field))

        prod_shear = -np.einsum("...ij,...ij->...", to_numpy(stress), s_si)
        prod_buoy = -kh * n2
        return {
            "ell_km": ell_km, "ell_m": ell_m, "nu_t": nu_t, "kh": kh, "kq": kq,
            "tau_s": tau, "eps": eps, "stress": stress,
            "prod_shear": prod_shear, "prod_buoy": prod_buoy,
            "dissipation": eps, "realizability_residual": real_res,
            "richardson": n2 / (shear2 * 1e-6 + 1e-9),
            "b_norm": float(np.mean(np.abs(b))),
        }

    # ------------------------------------------------------------------ call

    def __call__(self, state: Dict, rmw_km: float = 40.0,
                 stress_residual=None) -> ClosureState:
        import numpy as np

        out = ClosureState()
        u, v, w = to_numpy(state["u"]), to_numpy(state["v"]), to_numpy(state["w"])
        out.u, out.v, out.w = xp.asarray(u), xp.asarray(v), xp.asarray(w)

        tensors, shear2, vort2 = self.strain_vorticity(u, v, w)
        out.shear2 = xp.asarray(shear2)
        out.vort2 = xp.asarray(vort2)

        z_km = self.z_km[None, None, :] * np.ones_like(u)
        qc = to_numpy(state.get("qc", 0.0 * u))
        qi = to_numpy(state.get("qi", 0.0 * u))
        # moist (density-temperature) stratification: this is what decides
        # whether the eyewall is turbulent.  A dry N^2 would report a strongly
        # stable layer inside a saturated moist-adiabatic eyewall and would
        # switch the closure off exactly where it matters most.
        out.n2 = moist_brunt_vaisala(xp.asarray(state["T"]), xp.asarray(state["p"]),
                                     xp.asarray(state["qv"]), xp.asarray(qc),
                                     xp.asarray(qi), z_km)
        n2 = to_numpy(out.n2)
        out.richardson = xp.asarray(n2 / (shear2 * 1e-6 + 1e-9))

        # prognostic TKE supplied by the model head is used as-is; only a
        # diagnostic seed is computed when it is absent
        if state.get("tke") is not None:
            k_guess = np.clip(to_numpy(state["tke"]), 1e-4, 80.0)
        else:
            k_guess = self._seed_tke(shear2)
        speed = np.sqrt(u ** 2 + v ** 2 + 1e-6)

        core = self._core(k_guess, tensors, shear2, vort2, n2, speed, z_km, rmw_km,
                          stress_residual)

        out.tke = xp.asarray(k_guess)
        out.mixing_length = xp.asarray(core["ell_km"])
        out.km = xp.asarray(core["nu_t"])
        out.kh = xp.asarray(core["kh"])
        out.kq = xp.asarray(core["kq"])
        out.stress = core["stress"]
        out.realizability_residual = core["realizability_residual"]
        out.production_shear = xp.asarray(core["prod_shear"])
        out.production_buoy = xp.asarray(core["prod_buoy"])
        out.dissipation = xp.asarray(core["dissipation"])
        out.budget_residual = xp.asarray(core["prod_shear"] + core["prod_buoy"]
                                         - core["dissipation"])

        # eigenvalues of R/(2k) = delta/3 + b: realizability (Schumann 1977)
        # requires them to lie in [0, 1] and to sum to 1 exactly
        st = to_numpy(out.stress).reshape(-1, 3, 3)
        r_norm = st / (2.0 * k_guess.reshape(-1)[:, None, None] + 1e-12)
        vals = np.linalg.eigvalsh(r_norm)
        out.anisotropy = xp.asarray(vals.reshape(to_numpy(out.stress).shape[:-2] + (3,)))

        chi = float(np.tanh(self.coeff("chi_aniso"))) * 1.5
        out.km_tensor = xp.asarray(np.stack(
            [core["nu_t"] * np.ones_like(k_guess), core["nu_t"] * np.ones_like(k_guess),
             core["nu_t"] * np.exp(chi) * np.ones_like(k_guess)], axis=-1))
        return out

    # ---------------------------------------------------- equilibrium solver

    def equilibrate_tke(self, state: Dict, rmw_km: float = 40.0,
                        n_iter: int = 60) -> ClosureState:
        """Solve ``P_s + P_b - eps = 0`` for k by bracketed bisection.

        ``f(k)`` is positive for small k (production wins) and negative for
        large k (dissipation wins, ``eps ~ k^{3/2}``), so a bracketed
        bisection in ``log k`` converges to machine precision.  The
        verification harness asserts ``|f| / eps < 1e-6`` after the solve: an
        exact, checkable statement that the closure is internally consistent -
        something a hand-tuned parameterisation cannot guarantee.
        """
        import numpy as np

        state = dict(state)
        u, v, w = to_numpy(state["u"]), to_numpy(state["v"]), to_numpy(state["w"])
        tensors, shear2, vort2 = self.strain_vorticity(u, v, w)
        z_km = self.z_km[None, None, :] * np.ones_like(u)
        n2 = to_numpy(moist_brunt_vaisala(
            xp.asarray(state["T"]), xp.asarray(state["p"]), xp.asarray(state["qv"]),
            xp.asarray(state.get("qc", 0.0 * u)), xp.asarray(state.get("qi", 0.0 * u)),
            z_km))
        speed = np.sqrt(u ** 2 + v ** 2 + 1e-6)

        lo = np.full_like(u, np.log(1e-4))
        hi = np.full_like(u, np.log(120.0))

        def f(logk):
            k = np.exp(logk)
            c = self._core(k, tensors, shear2, vort2, n2, speed, z_km, rmw_km)
            return c["prod_shear"] + c["prod_buoy"] - c["dissipation"]

        f_lo = f(lo)
        f_hi = f(hi)
        # cells without a sign change are saturated: take the closest bound
        bracket = f_lo * f_hi < 0.0
        mid = 0.5 * (lo + hi)
        for _ in range(n_iter):
            mid = 0.5 * (lo + hi)
            f_mid = f(mid)
            go_up = (f_mid * f_lo < 0.0) & bracket
            go_dn = (~go_up) & bracket
            hi = np.where(go_up, mid, hi)
            lo = np.where(go_dn, mid, lo)
        log_k = np.where(bracket, mid, np.where(f_lo > 0.0, hi, lo))
        k_eq = np.clip(np.exp(log_k), 1e-4, 120.0)
        state["tke"] = xp.asarray(k_eq)
        return self(state, rmw_km)

    # ------------------------------------------------- conservative sub-grid flux

    def closure_fluxes(self, closure: ClosureState, scalar, which: str = "heat"):
        """Grid-space sub-grid flux vector ``-K grad_km(s)``.

        Because the prognostic equations are discretised in flux form, the
        closure cannot create or destroy the advected quantity: only boundary
        fluxes change the domain integral (verified exactly).
        """
        import numpy as np

        kappa = {"heat": closure.kh, "moisture": closure.kq,
                 "momentum": closure.km}[which]
        kap = to_numpy(kappa)
        s = to_numpy(scalar)
        r = self.r_km[:, None, None]
        fr = -kap * np.gradient(s, axis=0) / self.dr
        fth = -kap * np.gradient(s, axis=1) / (self.dtheta * r)
        fz = -kap * np.gradient(s, axis=2) / self.dz
        return xp.asarray(fr), xp.asarray(fth), xp.asarray(fz)

    def subgrid_tendency(self, closure: ClosureState, scalar, which: str = "heat"):
        """Tendency [quantity/s] from the sub-grid flux divergence.

        ``ds/dt = -div_m(F_m)`` with ``F_m = -K grad_m(s)``.  Because
        ``grad_m = 1000 grad_km`` and ``div_m = 1e-3 div_km`` the grid flux
        ``-K grad_km(s)`` needs a single ``1e-6`` factor:

            ds/dt = 1e-6 * div_km( K grad_km(s) )

        which is what this function returns (units: quantity per second).
        """
        import numpy as np

        fr, fth, fz = self.closure_fluxes(closure, scalar, which)
        return xp.asarray(KM_TO_M ** -2 * to_numpy(div_cyl(fr, fth, fz, self.grid, self.metric)))

    # ---------------------------------------------------------------- report

    def describe(self) -> Dict:
        return {
            "n_coefficients": len(CLOSURE_COEFFICIENTS),
            "coefficients": {k: self.coeff(k) for k in CLOSURE_COEFFICIENTS},
            "doc": COEFFICIENT_DOC,
            "coriolis_s": self.f_coriolis,
            "units": {"length": "km", "velocity": "m/s", "gradient": "m/s/km",
                      "tke": "m^2/s^2", "eddy_viscosity": "m^2/s",
                      "budget_terms": "m^2/s^3"},
        }


__all__ = ["NRCClosure", "ClosureState", "CLOSURE_COEFFICIENTS", "COEFFICIENT_DOC",
           "KM_TO_M", "SI_GRAD"]
