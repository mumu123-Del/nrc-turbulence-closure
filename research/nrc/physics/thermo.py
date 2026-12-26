"""Moist thermodynamics used by the closure and by the synthetic data engine.

Only the pieces needed for a self-consistent turbulence closure: saturation,
virtual potential temperature, moist static energy, and the moist Brunt-
Vaisala frequency that controls the buoyancy limit on the mixing length.
"""

from __future__ import annotations

from ..arraylib import xp, to_numpy


def esat_hpa(T_c):
    """Saturation vapour pressure (hPa), Bolton (1980)."""
    return 6.112 * xp.exp(17.67 * T_c / (T_c + 243.5))


def qsat(T_k, p_hpa):
    """Saturation mixing ratio (kg/kg)."""
    T_c = T_k - 273.15
    e = esat_hpa(T_c)
    q = 0.622 * e / xp.maximum(p_hpa - 0.378 * e, 1e-3)
    return q


def rh(qv, T_k, p_hpa):
    return qv / xp.maximum(qsat(T_k, p_hpa), 1e-9)


def virtual_temperature(T_k, qv, ql=0.0, qi=0.0):
    """Tv including condensate loading."""
    return T_k * (1.0 + 0.608 * qv - 1.0 * (ql + qi)) / (1.0 - (ql + qi) * 0.0)


def potential_temperature(T_k, p_hpa, p0: float = 1000.0):
    return T_k * (p0 / xp.maximum(p_hpa, 1.0)) ** 0.2857


def virtual_potential_temperature(T_k, qv, p_hpa, ql=0.0, qi=0.0):
    tv = virtual_temperature(T_k, qv, ql, qi)
    return tv * (1000.0 / xp.maximum(p_hpa, 1.0)) ** 0.2857


def moist_static_energy(T_k, qv, z_m, cp: float = 1005.7, g: float = 9.81, L: float = 2.5e6):
    return cp * T_k + g * z_m + L * qv


def brunt_vaisala(theta_v, z_m, g: float = 9.81):
    """N^2 from d(theta_v)/dz (theta_v in K, z in km -> returns s^-2).

    ``z_m`` may be a 1-D level array or a full 3-D mesh; the local spacing is
    averaged so the operator stays linear (and adjoint-testable).
    """
    import numpy as np

    z = np.asarray(to_numpy(z_m), dtype=float)
    dz = float(np.mean(np.gradient(z, axis=-1))) if z.ndim > 1 else float(np.mean(np.diff(z)))
    dth = np.gradient(to_numpy(theta_v), axis=-1) / max(dz * 1000.0, 1e-6)
    n2 = (g / np.maximum(to_numpy(theta_v), 1.0)) * dth
    return xp.asarray(n2)


def richardson_number(n2, shear2, eps: float = 1e-6):
    return n2 / (shear2 + eps)


def density_dry(T_k, p_hpa, rd: float = 287.05):
    return p_hpa * 100.0 / (rd * xp.maximum(T_k, 150.0))


def exner(p_hpa, p0: float = 1000.0, rd: float = 287.05, cp: float = 1005.7):
    return (xp.maximum(p_hpa, 1.0) / p0) ** (rd / cp)


__all__ = [
    "esat_hpa", "qsat", "rh", "virtual_temperature", "potential_temperature",
    "virtual_potential_temperature", "moist_static_energy", "brunt_vaisala",
    "richardson_number", "density_dry", "exner",
]


def density_potential_temperature(T_k, p_hpa, qv, ql=0.0, qi=0.0, rd: float = 287.05,
                                  rv: float = 461.5, p0: float = 1000.0):
    """theta_rho of Durran & Klemp (2008).

    ``theta_rho = theta (1 + q_v / eps) / (1 + q_v + q_l + q_i)`` with
    ``eps = R_d / R_v``.  In a saturated moist adiabat ``theta_rho`` is almost
    constant, so the moist Brunt-Vaisala frequency vanishes - the property
    that the dry formulation misses and that decides whether a tropical
    cyclone eyewall is turbulent at all.
    """
    import numpy as np

    eps = rd / rv
    theta = to_numpy(T_k) * (p0 / np.maximum(to_numpy(p_hpa), 1.0)) ** (rd / 1005.7)
    num = 1.0 + to_numpy(qv) / eps
    den = 1.0 + to_numpy(qv) + to_numpy(ql) + to_numpy(qi)
    return xp.asarray(theta * num / np.maximum(den, 1e-9))


def moist_brunt_vaisala(T_k, p_hpa, qv, ql, qi, z_m, g: float = 9.81):
    """Moist (density-temperature) Brunt-Vaisala frequency squared [s^-2]."""
    import numpy as np

    theta_rho = to_numpy(density_potential_temperature(T_k, p_hpa, qv, ql, qi))
    z = np.asarray(to_numpy(z_m), dtype=float)
    dz = float(np.mean(np.gradient(z, axis=-1))) if z.ndim > 1 else float(np.mean(np.diff(z)))
    dth = np.gradient(theta_rho, axis=-1) / max(dz * 1000.0, 1e-6)
    n2 = (g / np.maximum(theta_rho, 1.0)) * dth
    return xp.asarray(n2)
