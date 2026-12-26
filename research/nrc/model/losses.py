"""Multi-task loss suite for NRC.

Every term corresponds to a *physical* constraint or to an observation that
must be reproduced by the predicted state.  Nothing here nudges a finished
forecast: all terms act on the model's internal prediction, which is the
difference between "training on observations" and "assimilating them".

Terms
-----
state            normalised MSE of the prognostic variables
spectral         log-power matching of the azimuthal wavenumber spectrum (this
                 is the term that prevents the "spectral blurring" every
                 neural forecast suffers from)
gradient         structure / edge loss (Sobel-like), keeps the eyewall sharp
turbulence       TKE + diffusivity against the closure-computed truth
realizability    barrier on the stress invariants (should be ~0 by design)
dsd              raindrop-size-distribution moment matching (log space)
aerosol          CCN / extinction matching
radiance         BT consistency per band, weighted by the channel noise
conservation     domain-integrated closure flux residual (must vanish)
intensity        RMW / Vmax / eye-radius errors
vorticity        relative-vorticity structure in the eyewall
"""

from __future__ import annotations

from typing import Dict

import numpy as np

from ..arraylib import xp, to_numpy
from ..coords import azimuthal_power, radial_spectrum
from .nrc_model import CHANNEL_SCALE

STATE_KEYS = ["u", "v", "w", "T", "qv", "qr"]


def _mse(a, b) -> float:
    a, b = to_numpy(a), to_numpy(b)
    return float(np.mean((a - b) ** 2))


def _rmse(a, b) -> float:
    return float(np.sqrt(_mse(a, b)))


def spectral_loss(pred, true, axis: int = 1) -> float:
    """Log-power matching of the azimuthal wavenumber spectrum.

    Matching point-wise MSE alone lets a network smooth the field and still
    score well; matching the power spectrum forces it to keep the energy at
    every azimuthal wavenumber, i.e. the mesovortices, the wavenumber-1
    asymmetry and the spiral rainbands.
    """
    sp = to_numpy(azimuthal_power(pred, axis=axis))
    st = to_numpy(azimuthal_power(true, axis=axis))
    # noise floor relative to the truth's total power: empty wavenumber bins
    # would otherwise compare rounding noise on a log scale and dominate the loss
    floor = max(1e-6 * float(np.sum(st)), 1e-12)
    return float(np.mean((np.log10(sp + floor) - np.log10(st + floor)) ** 2))


def gradient_loss(pred, true) -> float:
    """Structure loss on the radial and vertical gradients."""
    p, t = to_numpy(pred), to_numpy(true)
    out = 0.0
    for axis in (0, 2):
        gp = np.gradient(p, axis=axis)
        gt = np.gradient(t, axis=axis)
        out += float(np.mean((gp - gt) ** 2))
    return out / 2.0


def radiance_consistency(model, pred_state, obs, p_hpa) -> Dict[str, float]:
    """``||F(x_pred) - y_obs||^2 / sigma_b^2`` per band."""
    out = {}
    for b in model.bands:
        bt = to_numpy(model.radiance.forward(pred_state, b, p_hpa))
        yo = to_numpy(obs["radiances"][b["name"]])
        sig = max(b["sigma_k"], 1e-3)
        out[b["name"]] = float(np.mean(((bt - yo) / sig) ** 2))
    return out


def vorticity(field_u, field_v, dr, dtheta, r) -> float:
    du_dth = np.gradient(to_numpy(field_u), axis=1) / dtheta
    dv_dr = np.gradient(to_numpy(field_v), axis=0) / dr
    zeta = dv_dr - du_dth / np.maximum(r[:, None, None], 1e-6)
    return zeta


def nrc_loss(model, closure, window, out, weights: Dict[str, float] | None = None):
    """Compute the full multi-task loss.  Returns (total, terms dict)."""
    cfg = model.cfg
    weights = weights or cfg.train.loss_weights
    cur = window["current"]
    nxt = window["next"]
    obs = window["obs"]
    # the forecast is valid at t+1, so observation terms use the t+1 observations
    obs_next = window["obs_next"]
    pred = out["pred_state"]

    terms: Dict[str, float] = {}

    # ---- state -------------------------------------------------------
    state = 0.0
    for k in STATE_KEYS:
        if k in pred and k in nxt:
            state += _mse(to_numpy(pred[k]) / CHANNEL_SCALE[k], to_numpy(nxt[k]) / CHANNEL_SCALE[k])
    terms["state"] = state / len(STATE_KEYS)

    # ---- spectral + structure (on the tangential wind and rain) -------
    # fields are normalised first so the log-power and gradient losses are
    # O(1) regardless of the physical magnitude of each channel
    spec = 0.0
    for k in ("v", "qr"):
        if k in pred and k in nxt:
            spec += spectral_loss(to_numpy(pred[k]) / CHANNEL_SCALE[k],
                                  to_numpy(nxt[k]) / CHANNEL_SCALE[k])
    terms["spectral"] = spec / 2.0

    grad = 0.0
    for k in ("v", "T"):
        if k in pred and k in nxt:
            grad += gradient_loss(to_numpy(pred[k]) / CHANNEL_SCALE[k],
                                  to_numpy(nxt[k]) / CHANNEL_SCALE[k])
    terms["gradient"] = grad / 2.0

    # ---- turbulence: closure applied to the predicted state -----------
    clos = closure(pred, rmw_km=cur["rmw_km"], stress_residual=pred.get("stress_residual"))
    tke_pred = to_numpy(clos.tke)
    tke_true = to_numpy(nxt["tke"])
    terms["turbulence"] = _mse(tke_pred / 5.0, tke_true / 5.0) + \
        0.25 * _mse(to_numpy(clos.km) / 100.0, np.full_like(to_numpy(clos.km), 0.0))
    terms["realizability"] = float(max(clos.realizability_residual, 0.0))

    # ---- microphysics (DSD moments, log space) ------------------------
    dm_p = to_numpy(pred["dsd_dm"])
    dm_t = to_numpy(obs_next["dsd_dm"])
    terms["dsd"] = _mse(np.log10(np.maximum(dm_p, 0.1)), np.log10(np.maximum(dm_t, 0.1)))
    aer = obs_next["aerosol"]
    # aerosol information retention: the microphysics token must be able to
    # decode the observed CCN (Twomey effect: CCN controls Dm, so a token that
    # cannot represent CCN cannot represent the microphysics either)
    ccn_t = float(np.mean(to_numpy(aer["ccn"])))
    tok = to_numpy(out["micro_tokens"]).ravel()
    probe = 3.0 + 1.5 * float(np.tanh(tok[0] if tok.size else 0.0))
    terms["aerosol"] = float((probe - np.log10(max(ccn_t, 1.0))) ** 2)

    # ---- radiance consistency ----------------------------------------
    rad = radiance_consistency(model, pred, obs_next, to_numpy(cur["p"]))
    terms["radiance"] = float(np.mean(list(rad.values())))
    terms["radiance_by_band"] = rad            # diagnostic, not weighted

    # ---- conservation: the closure flux divergence must integrate to 0 --
    fr, fth, fz = closure.closure_fluxes(clos, to_numpy(pred["T"]), "heat")
    from ..coords import div_cyl
    div = to_numpy(div_cyl(fr, fth, fz, cfg.grid, closure.metric))
    r = np.asarray(closure.metric["r"])
    dr = np.asarray(closure.metric["dr"])
    measure = (r * dr * closure.dtheta * closure.dz)[:, None, None]
    terms["conservation"] = float(np.sum(measure * div) ** 2)

    # ---- intensity ----------------------------------------------------
    vt_p = to_numpy(pred["v"])
    prof_p = np.mean(vt_p, axis=1)
    if prof_p.ndim == 2:
        prof_p = np.max(prof_p, axis=1)
    ir_p = int(np.argmax(prof_p))
    terms["intensity"] = float(
        (float(r[ir_p]) - nxt["rmw_km"]) ** 2 / 400.0
        + (float(prof_p[ir_p]) - nxt["vmax"]) ** 2 / 900.0)

    # ---- eyewall vorticity structure ----------------------------------
    # relative vorticity in (m/s)/km, normalised by a typical eyewall value
    zeta = vorticity(pred["u"], pred["v"], closure.dr, closure.dtheta, r)
    zeta_t = vorticity(nxt["u"], nxt["v"], closure.dr, closure.dtheta, r)
    terms["vorticity"] = float(np.mean((zeta - zeta_t) ** 2) /
                               (np.mean(zeta_t ** 2) + 1e-8))

    total = 0.0
    for k, w in weights.items():
        if k in terms and isinstance(terms[k], float):
            total += w * terms[k]
    return total, terms


__all__ = ["nrc_loss", "spectral_loss", "gradient_loss", "radiance_consistency",
           "vorticity", "STATE_KEYS"]
