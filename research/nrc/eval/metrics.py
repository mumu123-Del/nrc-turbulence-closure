"""Evaluation metrics: eye / eyewall structure, spectra, ensembles.

Skill metrics that a 0.25 deg global model *cannot* even be evaluated on, let
alone score well on:

* eye radius, eyewall tilt, radius of maximum wind, warm-core amplitude,
* azimuthal-wavenumber power spectrum and the "spectral blurring index"
  (the logarithmic deficit of power at high wavenumbers - the failure mode
  that makes every current neural forecast look smooth),
* TKE budget closure residual (a physics check, not a fit check),
* CRPS for the ensemble, intensity / track error.
"""

from __future__ import annotations

from typing import Dict

import numpy as np

from ..arraylib import to_numpy, xp
from ..coords import (azimuthal_power, cylindrical_grid, eye_radius, eyewall_tilt,
                      rmw, tangential_wind, axisymmetric_mean)


def _as(x):
    return to_numpy(x)


def structure_metrics(state, grid) -> Dict:
    vt, vr = tangential_wind(_as(state["u"]), _as(state["v"]), grid)
    vt_mean = _as(axisymmetric_mean(vt, axis=1))
    r_vmax, vmax = rmw(vt_mean, grid)
    r_eye = eye_radius(vt_mean, grid)
    tilt = eyewall_tilt(state.get("w", xp.asarray(np.zeros_like(_as(state["u"])))), grid)
    warm_core = float(np.max(_as(axisymmetric_mean(_as(state["T"]), axis=1))
                             - np.mean(_as(state["T"]))))
    return {
        "rmw_km": float(r_vmax),
        "vmax_ms": float(vmax),
        "eye_radius_km": float(r_eye),
        "eyewall_tilt_km": float(tilt),
        "warm_core_anomaly_k": float(warm_core),
    }


def spectral_blur_index(pred, true, axis: int = 1) -> Dict:
    """Logarithmic power deficit of the forecast per azimuthal wavenumber."""
    sp = np.maximum(_as(azimuthal_power(_as(pred), axis=axis)), 1e-30)
    st = np.maximum(_as(azimuthal_power(_as(true), axis=axis)), 1e-30)
    ratio_db = 10.0 * (np.log10(sp) - np.log10(st))
    n = len(ratio_db)
    low = ratio_db[: max(n // 4, 1)].mean()
    high = ratio_db[max(3 * n // 4, 1):].mean()
    return {
        "mean_db": float(np.mean(ratio_db)),
        "low_wavenumber_db": float(low),
        "high_wavenumber_db": float(high),
        "blurring_index": float(high - low),      # negative = forecast too smooth
    }


def tke_budget_residual(closure_state) -> Dict:
    b = _as(closure_state.budget_residual)
    eps = _as(closure_state.dissipation)
    ps = _as(closure_state.production_shear) + _as(closure_state.production_buoy)
    scale = np.abs(eps) + np.abs(ps)
    active = eps > 1e-3 * max(float(np.max(eps)), 1e-30)
    return {
        "l2_relative_active": float(np.linalg.norm(b[active]) /
                                     max(np.linalg.norm(scale[active]), 1e-30))
        if np.any(active) else 0.0,
        "fraction_active_cells": float(np.mean(active)) if active.size else 0.0,
    }


def crps(ensemble: np.ndarray, truth: np.ndarray) -> float:
    """Continuous ranked probability score for an ensemble of fields."""
    ens = np.asarray(ensemble)
    obs = np.asarray(truth)
    n = ens.shape[0]
    sorted_ens = np.sort(ens, axis=0)
    term1 = np.abs(sorted_ens - obs[None, ...]).mean(axis=0)
    term2 = 0.0
    for i in range(n - 1):
        term2 += np.abs(sorted_ens[i + 1] - sorted_ens[i])
    term2 = term2 / max(n, 1) * 0.5
    return float(np.mean(term1 - term2 / max(n - 1, 1) * (n - 1)))


def skill_summary(pred_state, true_state, grid) -> Dict:
    out = structure_metrics(pred_state, grid)
    true = structure_metrics(true_state, grid)
    out["rmw_error_km"] = abs(out["rmw_km"] - true["rmw_km"])
    out["vmax_error_ms"] = abs(out["vmax_ms"] - true["vmax_ms"])
    for key in ("v", "T", "qr"):
        if key in pred_state and key in true_state:
            out[f"rmse_{key}"] = float(np.sqrt(np.mean(
                (_as(pred_state[key]) - _as(true_state[key])) ** 2)))
    out["spectral"] = spectral_blur_index(pred_state["v"], true_state["v"])
    return out


__all__ = ["structure_metrics", "spectral_blur_index", "tke_budget_residual", "crps",
           "skill_summary"]
