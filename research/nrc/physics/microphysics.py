"""Microphysics: raindrop-size distributions, aerosol / CCN, collection.

Why this module exists: the DSD (raindrop size distribution) and the aerosol
size distribution are *the* observations that carry information about the
sub-grid turbulence and the microphysical pathway (CCN -> droplet ->
collision -> raindrop).  They are the bridge between what satellites see and
what the closure does.  NRC treats them as **training targets** so that the
network must internally represent the microphysical state that explains the
observed spectra - the opposite of using them to nudge/correct a forecast
after the fact.
"""

from __future__ import annotations

from typing import Dict

from ..arraylib import xp, to_numpy

# Lanczos log-gamma (g=7, n=9) so every moment is vectorised and differentiable
_LANCZOS_G = 7.0
_LANCZOS_COEF = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7,
]


def gammaln(x):
    """Vectorised Lanczos log-gamma, valid for x > 0."""
    import numpy as np

    z = np.asarray(to_numpy(x), dtype=float)
    if np.any(z <= 0):
        z = np.maximum(z, 1e-8)
    xx = np.where(z < 0.5, 1.0 - z, z)
    base = xx - 1.0
    a = _LANCZOS_COEF[0]
    t = base + _LANCZOS_G + 0.5
    for i in range(1, len(_LANCZOS_COEF)):
        a += _LANCZOS_COEF[i] / (base + i)
    out = 0.5 * np.log(2.0 * np.pi) + (base + 0.5) * np.log(t) - t + np.log(np.abs(a))
    # reflection formula for the small branch
    small = np.asarray(z < 0.5)
    if np.any(small):
        out = np.where(small, np.log(np.pi / np.sin(np.pi * np.asarray(z))) - out, out)
    return xp.asarray(out)


def gamma_fn(x):
    return xp.exp(gammaln(x))


# ------------------------------------------------------------------ DSD model

DSD_FALL_SPEED_A = 3.78      # m/s for D in mm
DSD_FALL_SPEED_B = 0.67


def dsd_from_moments(water_content, dm, mu):
    """Recover the gamma intercept ``N0`` and slope ``Lambda``.

    ``N(D) = N0 D^mu exp(-Lambda D)`` with
    ``Dm = (mu+4)/Lambda`` and
    ``W  = pi rho_w N0 Gamma(mu+4) / (6 Lambda^(mu+4))``.
    """
    import numpy as np

    w = np.maximum(to_numpy(water_content), 1e-12)     # g m^-3
    dm = np.maximum(to_numpy(dm), 0.05)                # mm
    mu = to_numpy(mu)
    lam = (mu + 4.0) / dm
    gl = to_numpy(gammaln(mu + 4.0))
    # W [g m^-3] = (pi/6) 1e-3 N0 Gamma(mu+4) / Lambda^(mu+4)  with D in mm
    n0 = 6.0 * w * 1.0e3 * lam ** (mu + 4.0) / (np.pi * np.exp(gl) + 1e-300)
    return xp.asarray(n0), xp.asarray(lam)


def dsd_moment(n0, lam, mu, order):
    """M_order = N0 Gamma(mu+order+1) / Lambda^(mu+order+1)   [D in mm]."""
    import numpy as np

    return xp.asarray(to_numpy(n0) * np.exp(to_numpy(gammaln(mu + order + 1.0)))
                      / to_numpy(lam) ** (mu + order + 1.0))


def dsd_number_concentration(n0, lam, mu):
    """Total drop number Nt = M0  [m^-3]."""
    return dsd_moment(n0, lam, mu, 0.0)


def rain_water_content(n0, lam, mu):
    """W = pi rho_w / 6 * M3  [g m^-3]."""
    import numpy as np

    m3 = to_numpy(dsd_moment(n0, lam, mu, 3.0))
    return xp.asarray(np.pi / 6.0 * 1.0e-3 * m3)


def mass_weighted_diameter(n0, lam, mu):
    import numpy as np
    m3 = to_numpy(dsd_moment(n0, lam, mu, 3.0))
    m4 = to_numpy(dsd_moment(n0, lam, mu, 4.0))
    return xp.asarray(m4 / np.maximum(m3, 1e-12))


def rain_rate(n0, lam, mu, rho_air=1.0, a=DSD_FALL_SPEED_A, b=DSD_FALL_SPEED_B):
    """R = pi rho_w / (6 rho_a) * a * M_(3+b)   [mm h^-1] with v = a D^b in m/s."""
    import numpy as np

    m3b = to_numpy(dsd_moment(n0, lam, mu, 3.0 + b))
    # R [mm/h] = (pi/6) * 3.6e-3 * a * M_(3+b)   (D in mm, N in m^-3 mm^-1)
    r = (np.pi / 6.0) * 3.6e-3 * a * m3b
    return xp.asarray(np.maximum(r, 0.0))


def reflectivity_dbz(n0, lam, mu):
    """Z = M6 (mm^6 m^-3) -> dBZ."""
    import numpy as np

    m6 = to_numpy(dsd_moment(n0, lam, mu, 6.0))
    z = np.maximum(m6, 1e-9)
    return xp.asarray(10.0 * np.log10(z))


def dsd_evaporation(n0, lam, mu, rh, temperature, ventilation=0.5):
    """Simplified drop evaporation / growth rate in a subsaturated layer.

    Larger drops evaporate more slowly ( ventilation / curvature ); the
    spectrum narrows as it falls through dry air, which is exactly the signal
    the network sees in the DSD moments.
    """
    import numpy as np

    dm = to_numpy(mass_weighted_diameter(n0, lam, mu))
    deficit = 1.0 - np.clip(to_numpy(rh), 0.0, 1.0)
    tau_ev = 40.0 * dm ** 0.5 / (ventilation + 1e-3)
    rate = -deficit / np.maximum(tau_ev, 1e-3)         # per second
    return xp.asarray(rate)


def spectrum_bins(n0, lam, mu, d_max=6.0, n_bins=30):
    """Discrete DSD spectrum (bin centres in mm, number concentration m^-3 mm^-1)."""
    import numpy as np

    edges = np.linspace(1e-3, d_max, n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    n0a = to_numpy(n0)
    mua = to_numpy(mu)
    lama = to_numpy(lam)
    spec = n0a * centers ** mua * np.exp(-lama * centers)
    return xp.asarray(centers), xp.asarray(spec)


# ------------------------------------------------------------ aerosol / CCN

AEROSOL_MODES = ["fine", "coarse", "sea_salt"]


def lognormal_number_pdf(r, n_tot, r_mode, sigma):
    """dN/dln r for a lognormal mode  [cm^-3]."""
    import numpy as np

    rr = np.asarray(to_numpy(r), dtype=float)
    s = float(np.log(max(float(sigma), 1.01)))
    return xp.asarray(to_numpy(n_tot) / (np.sqrt(2.0 * np.pi) * s)
                      * np.exp(-((np.log(rr) - np.log(np.maximum(to_numpy(r_mode), 1e-9))) ** 2)
                               / (2.0 * s ** 2)))


def adt_extinction_efficiency(x):
    """Anomalous-diffraction extinction efficiency for a sphere.

    ``Q(x) = 2 - 4 sin(x)/x + 4 (1-cos x)/x^2`` with ``x = 2 pi r / lambda``.
    ``Q -> 2`` in the geometric limit and ``Q -> 0`` for Rayleigh-sized
    particles, which is the behaviour needed to separate the fine and coarse
    aerosol modes in the 470/660/870/1020 nm channels.
    """
    import numpy as np

    xx = np.asarray(to_numpy(x), dtype=float)
    xx = np.maximum(xx, 1e-6)
    q = 2.0 - 4.0 * np.sin(xx) / xx + 4.0 * (1.0 - np.cos(xx)) / xx ** 2
    return xp.asarray(np.clip(q, 0.0, 4.0))


def aerosol_extinction(r, n_tot, r_mode, sigma, wavelength_nm=532.0):
    """Extinction coefficient [m^-1] for one lognormal mode."""
    import numpy as np

    lam_m = wavelength_nm * 1e-9
    q = to_numpy(adt_extinction_efficiency(2.0 * np.pi * to_numpy(r) * 1e-6 / lam_m))
    pdf = to_numpy(lognormal_number_pdf(r, n_tot, r_mode, sigma))   # cm^-3 per ln r
    # dN/dr [m^-3 m^-1] ; geometric cross section pi r^2
    dndr = pdf * 1e6 / np.maximum(to_numpy(r) * 1e-6, 1e-12)
    ext = np.trapezoid(dndr * q * np.pi * (to_numpy(r) * 1e-6) ** 2, to_numpy(r) * 1e-6)
    return xp.asarray(max(float(ext), 0.0))


def angstrom_from_ext(ext_dict: Dict[float, float]):
    """Angstrom exponent from extinction at two wavelengths."""
    import numpy as np

    keys = sorted(ext_dict)
    if len(keys) < 2:
        return xp.asarray(0.0)
    l1, l2 = keys[0], keys[-1]
    e1 = max(float(ext_dict[l1]), 1e-12)
    e2 = max(float(ext_dict[l2]), 1e-12)
    ang = -np.log(e2 / e1) / np.log(l2 / l1)
    return xp.asarray(float(ang))


def kohler_critical_supersaturation(r_dry_nm, kappa=0.3, temperature=293.15):
    """Koehler critical supersaturation s_c for a dry radius in nm.

    ``s_c = sqrt(4 A^3 / (27 B))`` with
    ``A = 2 sigma M_w / (R T rho_w)`` and ``B = kappa r_d^3``.
    """
    import numpy as np

    sigma_s = 0.072            # N/m
    m_w = 0.018015             # kg/mol
    r_gas = 8.3145
    rho_w = 1000.0
    a_coef = 2.0 * sigma_s * m_w / (r_gas * temperature * rho_w)
    r_d = np.maximum(to_numpy(r_dry_nm), 1.0) * 1e-9
    b_coef = float(kappa) * r_d ** 3
    sc = np.sqrt(4.0 * a_coef ** 3 / (27.0 * np.maximum(b_coef, 1e-30)))
    return xp.asarray(np.clip(sc, 0.0, 1.0))


def ccn_activation(r_grid, n_tot, r_mode, sigma, supersaturation, kappa=0.3,
                   temperature=293.15):
    """Number of CCN activated at a given supersaturation  [cm^-3].

    Integrates the lognormal aerosol spectrum over all radii whose
    ``s_c(r_d)`` is below the ambient supersaturation.
    """
    import numpy as np

    r = np.maximum(to_numpy(r_grid), 1e-4)          # micrometres
    sc = to_numpy(kohler_critical_supersaturation(r * 1.0e3,
                                                 kappa=kappa, temperature=temperature))
    pdf = to_numpy(lognormal_number_pdf(r, n_tot, r_mode, sigma))
    mask = sc <= float(supersaturation)
    if np.count_nonzero(mask) < 2:
        return xp.asarray(0.0)
    return xp.asarray(float(np.trapezoid(pdf[mask], np.log(r[mask]))))


# --------------------------------------------------- warm-rain collection

def autoconversion(qc, n_c, params=None):
    """Khairoutdinov-Kogan style autoconversion with learnable exponents."""
    import numpy as np

    p = params or {"a": 1350.0, "bq": 2.47, "bn": -1.79}
    qc_a = np.maximum(to_numpy(qc), 1e-10)
    n_a = np.maximum(to_numpy(n_c), 1.0)
    return xp.asarray(p["a"] * qc_a ** p["bq"] * (n_a / 1e6) ** p["bn"] * 1e-3)


def accretion(qc, qr, params=None):
    import numpy as np

    p = params or {"a": 67.0, "b": 1.15}
    return xp.asarray(p["a"] * np.maximum(to_numpy(qc), 1e-10)
                      * np.maximum(to_numpy(qr), 1e-10) ** p["b"] * 1e-3)


def micro_summary(n0, lam, mu, rho_air=1.0) -> Dict:
    return {
        "Nt": float(to_numpy(dsd_number_concentration(n0, lam, mu))),
        "Dm": float(to_numpy(mass_weighted_diameter(n0, lam, mu))),
        "W": float(to_numpy(rain_water_content(n0, lam, mu))),
        "R": float(to_numpy(rain_rate(n0, lam, mu, rho_air=rho_air))),
        "Z_dBZ": float(to_numpy(reflectivity_dbz(n0, lam, mu))),
    }


__all__ = [
    "gammaln", "gamma_fn", "dsd_from_moments", "dsd_moment",
    "dsd_number_concentration", "rain_water_content", "mass_weighted_diameter",
    "rain_rate", "reflectivity_dbz", "dsd_evaporation", "spectrum_bins",
    "lognormal_number_pdf", "adt_extinction_efficiency", "aerosol_extinction",
    "angstrom_from_ext", "kohler_critical_supersaturation", "ccn_activation",
    "autoconversion", "accretion", "micro_summary",
]
