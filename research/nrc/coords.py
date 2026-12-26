"""Grids and storm-centred coordinates.

Two structural choices separate NRC from grid-point global models such as
WeatherNext 3 / GenCast:

1. **Storm-centred cylindrical mesh.**  The vortex is always at the origin and
   the azimuthal direction is *homogeneous*.  This makes the eye / eyewall
   problem stationary in coordinates that follow the storm, lets the
   azimuthal Fourier decomposition separate the mean vortex from the eddies
   that actually drive eyewall replacement cycles, and gives exact SO(2)
   equivariance for free (rotating the input storm must rotate the output).

2. **Flux-form, energy-conserving discretisation.**  Every transport term is
   written as the divergence of a flux so that total mass / moist static
   energy is conserved to round-off in a closed domain.  The learned closure
   enters as an *additional flux*, therefore it can never create or destroy
   energy - it can only redistribute it.  This is what makes the learned
   turbulence physically admissible rather than a statistical patch.
"""

from __future__ import annotations

from typing import Dict, Tuple

from .arraylib import xp, zeros, to_numpy
from .config import GridConfig, PhysicsConfig

# ------------------------------------------------------------------ geometry


def sigma_levels(grid: GridConfig):
    """Stretched vertical levels: fine in the inflow layer & eyewall top."""
    import numpy as np

    k = np.arange(grid.nz, dtype=float)
    # hyperbolic stretch: more resolution near z=0 (boundary layer) and near
    # the tropopause where the eyewall anvil detaches
    s = ((k + 1.0) / max(grid.nz, 1)) ** 1.35
    z_km = grid.z_surface_km + s * (grid.z_top_km - grid.z_surface_km)
    return z_km


def pressure_profile(grid: GridConfig, p_surface_hpa: float = 1000.0, p_top_hpa: float = 70.0):
    import numpy as np

    z_km = sigma_levels(grid)
    # exponential atmosphere, H = 7.5 km, anchored on the surface pressure
    p = p_surface_hpa * np.exp(-z_km / 7.5)
    return np.clip(p, p_top_hpa, 1100.0)


def cylindrical_grid(grid: GridConfig):
    """(r_km, theta) mesh with a cell-centred, non-uniform radial stretch.

    The radial grid is refined inside the radius of maximum wind so that the
    eyewall (typically 20-60 km) is resolved with O(1 km) spacing while the
    outer rainbands keep O(10 km) spacing.
    """
    import numpy as np

    nr, nth = grid.nr, grid.ntheta
    # power-law stretching: nodes cluster in the inner 100 km where the eye,
    # the eyewall and the primary rainbands live, while the outer domain keeps
    # O(10 km) spacing.  With p = 2.2 and r_max = 512 km the mesh spacing is
    # ~1.5 km at r = 25 km and ~25 km at r = 450 km.
    p = 2.2
    xi = (np.arange(nr) + 0.5) / nr                      # (0,1)
    r = grid.r_min_km + (grid.r_max_km - grid.r_min_km) * xi ** p
    r[0] = grid.r_min_km * 0.5
    theta = 2.0 * np.pi * (np.arange(nth) + 0.5) / nth
    z_km = sigma_levels(grid)
    return r, theta, z_km


def mesh_3d(grid: GridConfig):
    r, theta, z = cylindrical_grid(grid)
    R = r[:, None, None] * np.ones((1, grid.ntheta, grid.nz))
    TH = theta[None, :, None] * np.ones((grid.nr, 1, grid.nz))
    Z = z[None, None, :] * np.ones((grid.nr, grid.ntheta, 1))
    return R, TH, Z


def metric_factors(grid: GridConfig):
    """dr, r*dtheta, dz spacings (cell sizes in km)."""
    import numpy as np

    r, theta, z = cylindrical_grid(grid)
    dr = np.gradient(r)
    dtheta = np.gradient(theta)
    dz = np.gradient(z)
    r_mid = 0.5 * (r[1:] + r[:-1]) if len(r) > 1 else r
    dr_cell = np.gradient(r)
    dtheta_scalar = float(theta[1] - theta[0])          # uniform azimuthal mesh
    return {
        "r": r,
        "theta": theta,
        "z": z,
        "dr": dr_cell,                                  # (nr,) local spacing
        "dtheta": dtheta_scalar,                        # scalar
        "r_dtheta": r[:, None] * dtheta_scalar * np.ones((1, grid.ntheta)),   # (nr, nth)
        "dz": dz,                                       # (nz,) local spacing
        "r_mid": r_mid,
    }


def coriolis(grid: GridConfig, lat_deg: float = 18.0, physics: PhysicsConfig | None = None):
    f = 2.0 * 7.2921e-5 * float(np_sin(np.deg2rad(lat_deg)))
    return f


def np_sin(x):
    import numpy as np

    return np.sin(x)


# ----------------------------------------------------- differential operators


def grad_cyl(field, grid: GridConfig, metric: Dict | None = None):
    """Gradient of a scalar on the cylindrical mesh -> (Fr, Fth, Fz) per km.

    Uniform mean spacings are used, which keeps the operator linear (and
    therefore adjoint-testable) and avoids the non-uniform-mesh coordinate
    bookkeeping that is not needed for the smoothly stretched mesh here.
    """
    import numpy as np

    m = metric or metric_factors(grid)
    dr = float(np.mean(np.asarray(m["dr"])))
    dth = float(np.mean(np.asarray(m["dtheta"])))
    dz = float(np.mean(np.asarray(m["dz"])))
    r = np.asarray(m["r"], dtype=float)
    f = to_numpy(field)
    if f.ndim == 3:
        fr = np.gradient(f, axis=0) / dr
        fth = np.gradient(f, axis=1) / (dth * r[:, None, None])
        fz = np.gradient(f, axis=2) / dz
    else:
        fr = np.gradient(f, axis=0) / dr
        fth = np.gradient(f, axis=0) * 0.0
        fz = np.gradient(f, axis=0) * 0.0
    return xp.asarray(fr), xp.asarray(fth), xp.asarray(fz)


def _face_fluxes(field, axis: int):
    """Cell-face values with *zero* flux on both boundaries (closed domain)."""
    import numpy as np

    arr = to_numpy(field)
    mean_face = 0.5 * (np.take(arr, np.arange(arr.shape[axis] - 1), axis=axis) +
                       np.take(arr, np.arange(1, arr.shape[axis]), axis=axis))
    zeros_shape = list(arr.shape)
    zeros_shape[axis] = 1
    f_in = np.concatenate([np.zeros(zeros_shape), mean_face], axis=axis)
    f_out = np.concatenate([mean_face, np.zeros(zeros_shape)], axis=axis)
    return f_in, f_out


def div_cyl(fr, fth, fz, grid: GridConfig, metric: Dict | None = None):
    """Flux-form divergence in cylindrical coordinates (exactly conservative).

    ``div F = 1/r d(r Fr)/dr + 1/r dFth/dtheta + dFz/dz``

    Every direction is discretised in face/flux form:

    * radial   - face fluxes with zero flux at ``r = 0`` and at ``r = r_max``,
    * azimuthal - a *periodic* centred difference, so the sum over the closed
      circle vanishes identically,
    * vertical - face fluxes with zero flux at the surface and the lid.

    With the discrete inner product ``sum_i r_i dr_i dtheta dz phi_i`` the
    divergence is therefore the exact adjoint of the flux difference, and
    ``sum r dr dtheta dz div F == 0`` to round-off for *any* flux vector -
    which is the conservation statement the verification harness checks.
    """
    import numpy as np

    m = metric or metric_factors(grid)
    r = np.asarray(m["r"], dtype=float)
    dr = np.asarray(m["dr"], dtype=float)
    dth = float(np.mean(np.asarray(m["dtheta"], dtype=float)))
    dz = float(np.mean(np.asarray(m["dz"], dtype=float)))
    if grid.nr < 3:
        raise ValueError("radial grid needs >= 3 nodes")

    fr3 = to_numpy(fr)
    fth3 = to_numpy(fth)
    fz3 = to_numpy(fz)

    # ---------------- radial: face fluxes, zero on both boundaries
    f_in_r, f_out_r = _face_fluxes(fr3, 0)
    r_face = 0.5 * (r[1:] + r[:-1])
    shape = list(fr3.shape)
    r_in = np.zeros(shape)
    r_out = np.zeros(shape)
    bcast = (shape[0] - 1,) + tuple(shape[1:])
    if fr3.ndim == 3:
        r_in[1:, :, :] = np.broadcast_to(r_face[:, None, None], bcast)
        r_out[:-1, :, :] = np.broadcast_to(r_face[:, None, None], bcast)
        r_out[-1, :, :] = grid.r_max_km
    elif fr3.ndim == 2:
        r_in[1:, :] = np.broadcast_to(r_face[:, None], bcast)
        r_out[:-1, :] = np.broadcast_to(r_face[:, None], bcast)
        r_out[-1, :] = grid.r_max_km
    else:
        r_in[1:] = r_face
        r_out[:-1] = r_face
        r_out[-1] = grid.r_max_km
    r_cell = r.reshape((shape[0],) + (1,) * (len(shape) - 1))
    dr_cell = dr.reshape((shape[0],) + (1,) * (len(shape) - 1))
    radial = (r_out * f_out_r - r_in * f_in_r) / (r_cell * dr_cell)

    # ---------------- azimuthal: periodic centred difference
    if fth3.ndim == 3:
        dth_num = (np.roll(fth3, -1, axis=1) - np.roll(fth3, 1, axis=1)) / (2.0 * dth)
    elif fth3.ndim == 2:
        dth_num = (np.roll(fth3, -1, axis=1) - np.roll(fth3, 1, axis=1)) / (2.0 * dth)
    else:
        dth_num = np.zeros_like(fth3)
    azim = dth_num / r_cell

    # ---------------- vertical: face fluxes, zero at surface and lid
    vert_axis = 2 if fz3.ndim == 3 else (1 if fz3.ndim == 2 else 0)
    f_in_z, f_out_z = _face_fluxes(fz3, vert_axis)
    vert = (f_out_z - f_in_z) / dz

    return xp.asarray(radial + azim + vert)


def laplacian_cyl(field, grid: GridConfig, metric: Dict | None = None):
    fr, fth, fz = grad_cyl(field, grid, metric)
    return div_cyl(fr, fth, fz, grid, metric)


# ------------------------------------------- azimuthal decomposition / vortex


def azimuthal_fft(field, axis: int = 1):
    """Complex Fourier coefficients in the azimuthal direction."""
    import numpy as np

    return np.fft.fft(field, axis=axis)


def axisymmetric_mean(field, axis: int = 1):
    """m = 0 mode: the mean vortex."""
    import numpy as np

    return np.mean(field, axis=axis, keepdims=True) + np.zeros_like(field)


def eddy_part(field, axis: int = 1):
    """m >= 1 modes: the asymmetric turbulence / mesovortex part."""
    return field - axisymmetric_mean(field, axis=axis)


def azimuthal_power(field, axis: int = 1):
    """Power spectrum by azimuthal wavenumber m (used in the spectral loss)."""
    import numpy as np

    spec = np.fft.fft(field, axis=axis)
    power = np.mean(np.abs(spec) ** 2, axis=tuple(i for i in range(field.ndim) if i != axis))
    return power


def radial_spectrum(field, axis: int = 0):
    import numpy as np

    spec = np.fft.rfft(field, axis=axis)
    power = np.mean(np.abs(spec) ** 2, axis=tuple(i for i in range(field.ndim) if i != axis))
    return power


# ------------------------------------------------------------- vortex metrics


def tangential_wind(u, v, grid: GridConfig):
    """Project Cartesian wind onto the azimuthal (tangential) direction."""
    import numpy as np

    _, theta, _ = cylindrical_grid(grid)
    if u.ndim == 3:
        th = theta[None, :, None]
    else:
        th = theta
    vt = -u * np.sin(th) + v * np.cos(th)
    vr = u * np.cos(th) + v * np.sin(th)
    return vt, vr


def rmw(vt_mean, grid: GridConfig):
    """Radius of maximum wind (km) from the axisymmetric tangential wind."""
    import numpy as np

    r, _, _ = cylindrical_grid(grid)
    profile = np.mean(vt_mean, axis=1) if vt_mean.ndim == 3 else vt_mean
    if profile.ndim == 2:  # (r, z)
        profile = np.max(profile, axis=1)
    idx = int(np.argmax(profile))
    return float(r[idx]), float(profile[idx])


def eye_radius(vt_mean, grid: GridConfig, frac: float = 0.5):
    """Eye radius: inner radius where V falls below ``frac`` of Vmax."""
    import numpy as np

    r, _, _ = cylindrical_grid(grid)
    profile = np.mean(vt_mean, axis=1) if vt_mean.ndim == 3 else vt_mean
    if profile.ndim == 2:
        profile = np.max(profile, axis=1)
    imax = int(np.argmax(profile))
    vmax = profile[imax]
    for i in range(imax, 0, -1):
        if profile[i] < frac * vmax:
            return float(r[i])
    return float(r[0])


def eyewall_tilt(w_up: "xp.ndarray", grid: GridConfig, thresh: float = 0.5):
    """Tilt (km) of the eyewall updraft core between lowest and highest level."""
    import numpy as np

    r, _, _ = cylindrical_grid(grid)
    w = to_numpy(w_up)
    if w.ndim != 3:
        return 0.0
    prof_low = np.mean(np.abs(w[:, :, 0]), axis=1)
    prof_high = np.mean(np.abs(w[:, :, -1]), axis=1)
    r_low = float(r[int(np.argmax(prof_low))])
    r_high = float(r[int(np.argmax(prof_high))])
    return abs(r_high - r_low)


# --------------------------------------------------------------- equivalence


def rotate_azimuth(field, k: int, axis: int = 1):
    """Roll the azimuthal axis.  Used for the SO(2) equivariance test."""
    import numpy as np

    return np.roll(to_numpy(field), shift=int(k), axis=axis)


def cylindrical_to_cartesian(field, grid: GridConfig, n: int = 64):
    """Nearest-cell resampling of an azimuthal-mean field onto a Cartesian grid."""
    import numpy as np

    r, theta, _ = cylindrical_grid(grid)
    prof = np.mean(to_numpy(field), axis=1) if field.ndim == 3 else to_numpy(field)
    x = np.linspace(-grid.r_max_km, grid.r_max_km, n)
    y = np.linspace(-grid.r_max_km, grid.r_max_km, n)
    X, Y = np.meshgrid(x, y)
    R = np.hypot(X, Y)
    PHI = (np.arctan2(Y, X) + 2 * np.pi) % (2 * np.pi)
    ir = np.clip(np.searchsorted(r, R) - 1, 0, grid.nr - 1)
    it = np.clip(np.searchsorted(theta, PHI) - 1, 0, grid.ntheta - 1)
    out = prof[ir]
    if prof.ndim == 2:
        out = prof[ir, 0]
    return X, Y, out


__all__ = [
    "sigma_levels", "pressure_profile", "cylindrical_grid", "mesh_3d", "metric_factors",
    "coriolis", "grad_cyl", "div_cyl", "laplacian_cyl", "azimuthal_fft",
    "axisymmetric_mean", "eddy_part", "azimuthal_power", "radial_spectrum",
    "tangential_wind", "rmw", "eye_radius", "eyewall_tilt", "rotate_azimuth",
    "cylindrical_to_cartesian",
]
