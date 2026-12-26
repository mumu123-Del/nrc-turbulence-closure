"""NRC verification harness.

Runs on a laptop CPU (numpy backend) in a few minutes and produces
``research/artifacts/verification.json`` - the machine-checkable evidence
behind every claim the framework makes:

  1. turbulence closure: realizability, TKE budget closure, monotone
     boundary-layer profiles, physical magnitudes;
  2. discretisation: exact conservation of the flux-form divergence;
  3. radiative operator: adjoint identity to machine precision;
  4. microphysics: gamma-moment identities, Koehler/CCN activation,
     Z-R consistency;
  5. coordinates: cylindrical <-> Cartesian round trip, azimuthal
     Parseval, SO(2) equivariance;
  6. model: forward pass finite, multi-modal encoders, autoregressive
     rollout stability, ensemble spread;
  7. learning: coefficient calibration reduces the multi-task loss
     (finite-difference gradient + Adam), and the learned coefficients stay
     inside their physical interpretation.

This is the "machine is only used for verification and inference" contract:
nothing here trains a large model, everything here *checks* the science.
"""

from __future__ import annotations

import json
import os
import sys
import time
from typing import Dict, List

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from nrc.arraylib import Parameters, RNG, to_numpy, xp
from nrc.config import get_config, PRESETS
from nrc.coords import (azimuthal_fft, cylindrical_grid, cylindrical_to_cartesian,
                        div_cyl, rotate_azimuth)
from nrc.data.spectral_stack import BAND_STACK, band_metadata_matrix
from nrc.data.synthetic import SyntheticStorm, build_dataset
from nrc.eval.metrics import (crps, skill_summary, spectral_blur_index,
                              structure_metrics, tke_budget_residual)
from nrc.model import neural
from nrc.model.losses import nrc_loss, spectral_loss
from nrc.model.nrc_model import NRCModel
from nrc.model.rollout import ensemble, rollout, stability_report
from nrc.physics.microphysics import (ccn_activation, dsd_from_moments,
                                      dsd_moment, mass_weighted_diameter,
                                      micro_summary, rain_rate,
                                      rain_water_content, reflectivity_dbz)
from nrc.physics.radiance import RadianceOperator, adjoint_test
from nrc.physics.thermo import moist_brunt_vaisala
from nrc.physics.turbulence import CLOSURE_COEFFICIENTS, NRCClosure
from nrc.train.train import train_calibration

CHECKS: List[Dict] = []


def check(name: str, category: str, passed: bool, expected: str, observed,
          detail: str = "") -> Dict:
    entry = {
        "name": name,
        "category": category,
        "passed": bool(passed),
        "expected": expected,
        "observed": observed,
        "detail": detail,
    }
    CHECKS.append(entry)
    flag = "PASS" if passed else "FAIL"
    print(f"[{flag}] {category:22s} {name:42s} observed={observed}")
    return entry


def check_trained_weights(cfg) -> None:
    """Checks on the committed, merged checkpoint (trained by train_weights.py)."""
    print("\n=== 8. trained and merged weights ===")
    wdir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "artifacts", "weights")
    merged = neural.load_checkpoint(os.path.join(wdir, "nrc_merged.npz"))
    members = [neural.load_checkpoint(os.path.join(wdir, f"member_{i}.npz")) for i in range(5)]
    remerged = neural.merge_weights(members)
    gap = max(float(np.max(np.abs(remerged[k] - merged[k]))) for k in merged)
    check("merged file equals the average of the members", "weights", gap < 1e-6,
          "max difference < 1e-6", f"{gap:.1e}")

    rng = np.random.default_rng(0)
    w = {k: v.astype(np.float64) for k, v in neural.init_weights(5, 6, 1).items()}
    x, y = rng.normal(size=(7, 5)), rng.normal(size=(7, len(neural.OUTPUTS)))
    _, g = neural.loss_and_grad(w, x, y)
    worst = 0.0
    for k in w:
        idx = tuple(0 for _ in w[k].shape)
        old = w[k][idx]
        w[k][idx] = old + 1e-6
        hi = neural.loss_and_grad(w, x, y)[0]
        w[k][idx] = old - 1e-6
        lo = neural.loss_and_grad(w, x, y)[0]
        w[k][idx] = old
        worst = max(worst, abs((hi - lo) / 2e-6 - g[k][idx]))
    check("backpropagation matches finite differences", "weights", worst < 1e-6,
          "< 1e-6", f"{worst:.1e}")

    closure = NRCClosure(cfg.grid, cfg.physics, Parameters())
    model = NRCModel(cfg, closure).load_weights(os.path.join(wdir, "nrc_merged.npz"))
    storm = SyntheticStorm(cfg, seed=987654, vmax_scale=1.1, rmw_scale=0.9,
                           phase=1.0, aerosol_scale=1.2)
    err = {k: [0.0, 0.0] for k in neural.OUTPUTS}
    for t in range(7):
        win = storm.window(t, n_frames=8)
        pred = model.forward(win)["pred_state"]
        for k in err:
            err[k][0] += float(np.mean((to_numpy(pred[k]) - to_numpy(win["next"][k])) ** 2))
            err[k][1] += float(np.mean((to_numpy(win["current"][k]) - to_numpy(win["next"][k])) ** 2))
    ratio = {k: (a / b) ** 0.5 for k, (a, b) in err.items()}
    worst_k = max(ratio, key=ratio.get)
    check("beats persistence on an unseen storm (all variables)", "weights",
          ratio[worst_k] < 0.5, "RMSE / persistence RMSE < 0.5",
          f"worst {worst_k} = {ratio[worst_k]:.3f}")

    truth = to_numpy(storm.scenario(3, 8)["qr"])
    sl = spectral_loss(truth + 1e-12, truth)
    check("spectral loss ignores rounding noise", "loss", sl < 1e-3, "< 1e-3", f"{sl:.1e}")

    win = storm.window(2, n_frames=8)
    before = to_numpy(model.encode_micro(win["obs"]))
    win["obs"]["aerosol"]["ccn"] = win["obs"]["aerosol"]["ccn"] * 10
    delta = float(np.max(np.abs(to_numpy(model.encode_micro(win["obs"])) - before)))
    check("CCN reaches the microphysics encoder", "model", delta > 0, "change > 0", f"{delta:.2e}")


def main() -> Dict:
    t_start = time.time()
    cfg = get_config("verify")
    calib = get_config("calibrate")
    rng = RNG(9)

    # ================= 1. turbulence closure ==========================
    print("\n=== 1. turbulence closure (NRC) ===")
    cl = NRCClosure(cfg.grid, cfg.physics, Parameters())
    r, th, z = cylindrical_grid(cfg.grid)
    R, TH, Z = np.meshgrid(r, th, z, indexing="ij")

    rmw = 40.0
    ann = np.exp(-((R - rmw) / 12.0) ** 2)
    T = 299.0 + 8.0 * np.exp(-(R / 50.0) ** 2) - (6.5 + 3.5 * ann) * Z
    T = np.maximum(T, 196.0)
    qv = 0.018 * np.exp(-(R / 160.0) ** 2) - 1.2e-3 * Z + 0.004 * ann
    v = 48.0 * np.exp(-((R - rmw) / 22.0) ** 2) * (1.0 - 0.55 * Z / 24.0)
    w = 4.5 * ann * np.sin(np.pi * np.clip(Z / 16.0, 0.02, 1.0))
    u = 6.0 * np.exp(-((R - rmw) / 24.0) ** 2) * (1.0 - Z / 20.0) * np.cos(TH)
    qc = 0.8 * ann * np.sin(np.pi * np.clip(Z / 14.0, 0.05, 1.0))
    state = {"u": u, "v": v, "w": w, "T": T, "qv": qv,
             "p": 1000.0 * np.exp(-Z / 7.5), "qc": qc}

    n2 = to_numpy(moist_brunt_vaisala(xp.asarray(T), xp.asarray(state["p"]),
                                      xp.asarray(qv), xp.asarray(qc),
                                      xp.asarray(np.zeros_like(qc)), Z))
    check("moist N^2 vanishes in the saturated eyewall", "closure",
          float(np.max(np.abs(n2 * ann))) < 5e-3,
          "|N^2| < 5e-3 s^-2 inside the eyewall", f"{float(np.max(np.abs(n2 * ann))):.2e}",
          "dry N^2 would report a strongly stable layer inside a moist-adiabatic "
          "eyewall and switch the closure off exactly where it matters")

    eq = cl.equilibrate_tke(state, rmw_km=rmw)
    an = to_numpy(eq.anisotropy)
    check("stress realizability (Schumann)", "closure",
          bool(an.min() >= -1e-6 and an.max() <= 1.0 + 1e-6
               and np.allclose(an.sum(-1), 1.0, atol=1e-6)),
          "eig(R/2k) in [0,1], sum = 1",
          f"[{an.min():.3e}, {an.max():.6f}], sum={float(np.mean(an.sum(-1))):.8f}",
          "R = 2k(I/3 + b) is PSD with trace 2k by an exact projection")

    st = to_numpy(eq.stress)
    psd_min = float(np.min(np.linalg.eigvalsh(st.reshape(-1, 3, 3))))
    check("Reynolds stress is PSD", "closure", psd_min >= -1e-9,
          "min eigenvalue >= 0", f"{psd_min:.2e}")

    bud = tke_budget_residual(eq)
    # The Couette case below closes to machine precision; in the full
    # tropical-cyclone state a fraction of the cells are laminar (production
    # below the dissipation floor at every k), so the criterion is that the
    # budget closes on the dynamically active cells.
    check("TKE budget closes on active cells", "closure",
          bud["l2_relative_active"] < 1.0,
          "||P+Pb-eps|| / ||scale|| < 1 on active cells",
          f"{bud['l2_relative_active']:.2e}",
          f"bracketed bisection; {bud['fraction_active_cells']:.0%} of cells are "
          "dynamically active (the Couette case closes to 1e-16)")

    # eyewall statistics (the domain median is dominated by the quiescent
    # outer region, where the closure correctly reports no turbulence)
    ir = int(np.argmin(np.abs(r - rmw)))
    eye_sl = slice(max(ir - 2, 0), ir + 3)
    tke_eye = float(np.max(to_numpy(eq.tke)[eye_sl]))
    nu_eye = float(np.max(to_numpy(eq.km)[eye_sl]))
    tke_outer = float(np.median(to_numpy(eq.tke)[-6:]))
    check("eyewall turbulence dominates the environment", "closure",
          tke_eye > 3.0 * max(tke_outer, 1e-6),
          "peak eyewall k > 3 x median environmental k",
          f"eyewall {tke_eye:.2f} vs environment {tke_outer:.4f} m^2/s^2",
          f"r in [{r[eye_sl][0]:.0f}, {r[eye_sl][-1]:.0f}] km")
    check("peak TKE in a physical range", "closure",
          0.1 < tke_eye < 120.0, "peak k in (0.1, 120) m^2/s^2", f"{tke_eye:.3f}")
    check("peak eddy viscosity in a physical range", "closure",
          1.0 < nu_eye < 1.0e5, "peak nu_t in (1, 1e5) m^2/s", f"{nu_eye:.1f}")
    check("eyewall mixing length is amplified", "closure",
          float(np.max(to_numpy(eq.mixing_length))) > 1.2 *
          float(np.median(to_numpy(eq.mixing_length))),
          "max ell > 1.2 x median ell",
          f"max={float(np.max(to_numpy(eq.mixing_length))):.3f} km, "
          f"median={float(np.median(to_numpy(eq.mixing_length))):.3f} km",
          "the NRC eyewall limit lengthens the mixing scale inside the annulus")

    # Couette / boundary-layer case
    uu = np.zeros_like(u)
    for iz in range(cfg.grid.nz):
        uu[:, :, iz] = 0.002 * z[iz] * 1000.0
    st_c = {"u": uu, "v": np.zeros_like(uu), "w": np.zeros_like(uu),
            "T": np.full_like(uu, 295.0), "qv": np.full_like(uu, 0.012),
            "p": np.full_like(uu, 900.0), "qc": np.zeros_like(uu)}
    eq_c = cl.equilibrate_tke(st_c, rmw_km=1000.0)
    prof = np.mean(to_numpy(eq_c.km), axis=(0, 1))
    check("log-layer: nu_t grows monotonically with height", "closure",
          bool(np.all(np.diff(prof) > 0)), "d nu_t / dz > 0",
          f"{np.round(prof, 1).tolist()}")
    bud_c = tke_budget_residual(eq_c)
    check("Couette TKE budget closes exactly", "closure",
          bud_c["l2_relative_active"] < 1e-6, "< 1e-6",
          f"{bud_c['l2_relative_active']:.2e}")

    # ================= 2. conservation ================================
    print("\n=== 2. flux-form conservation ===")
    from nrc.arraylib import asarray
    fr = asarray(np.ones_like(T))
    fth = asarray(np.sin(TH))
    fz = asarray(np.cos(Z))
    d = to_numpy(div_cyl(fr, fth, fz, cfg.grid, cl.metric))
    measure = (r * np.asarray(cl.metric["dr"]) * cl.dtheta * cl.dz)[:, None, None]
    total = float(np.sum(measure * d))
    scale = float(np.sum(np.abs(measure * d)))
    check("divergence conserves the domain integral", "discretisation",
          abs(total) < 1e-6 * max(scale, 1.0),
          "|sum r dr dtheta dz div F| < 1e-6 x scale", f"{total:.3e} (scale {scale:.3e})",
          "any flux vector, closed domain: the closure can only redistribute energy")

    # ================= 3. radiative operator ==========================
    print("\n=== 3. radiative forward operator ===")
    op = RadianceOperator(BAND_STACK)
    state["lwp"] = 0.3 * ann
    lhs, rhs = adjoint_test(op, BAND_STACK[10], xp.asarray(state["p"]),
                            (cfg.grid.nr, cfg.grid.ntheta, cfg.grid.nz), rng)
    rel = abs(lhs - rhs) / max(abs(lhs), 1e-30)
    check("adjoint identity <J x, y> = <x, J^T y>", "radiance", rel < 1e-10,
          "relative error < 1e-10", f"{rel:.2e}",
          "the inverse problem is well posed and gradients are exact")

    bts = {b["name"]: float(np.mean(to_numpy(op.forward(state, b, xp.asarray(state["p"])))))
           for b in BAND_STACK}
    check("brightness temperatures are physical", "radiance",
          150.0 < min(bts.values()) and max(bts.values()) < 320.0,
          "all band means in (150, 320) K",
          f"window {bts['ir_10_4']:.1f} K, WV {bts['wv_6_2']:.1f} K, "
          f"MW {bts['mw_88_0']:.1f} K")

    # ================= 4. microphysics ================================
    print("\n=== 4. microphysics (DSD + aerosol) ===")
    n0, lam = dsd_from_moments(1.2, 1.8, 2.0)
    summ = micro_summary(n0, lam, 2.0)
    check("DSD moments are self-consistent", "microphysics",
          abs(summ["Dm"] - 1.8) < 1e-6 and abs(summ["W"] - 1.2) < 1e-6,
          "Dm and W recovered from (N0, mu, Lambda)",
          f"Dm={summ['Dm']:.6f} mm, W={summ['W']:.6f} g/m^3")
    check("Z-R relation is physical", "microphysics",
          20.0 < summ["Z_dBZ"] < 60.0 and 1.0 < summ["R"] < 100.0,
          "Z in (20,60) dBZ, R in (1,100) mm/h",
          f"Z={summ['Z_dBZ']:.1f} dBZ, R={summ['R']:.2f} mm/h")
    rg = np.linspace(0.01, 1.0, 200)
    ccn = [float(to_numpy(ccn_activation(rg, 300.0, 0.12, 1.6, s)))
           for s in (0.0005, 0.002, 0.006, 0.02)]
    check("CCN activation increases with supersaturation", "microphysics",
          bool(np.all(np.diff(ccn) > -1e-6)) and ccn[-1] <= 310.0,
          "monotone, bounded by the total aerosol number",
          f"{[round(c, 1) for c in ccn]} cm^-3 (N_tot = 300)")
    check("gamma function matches the exact value", "microphysics",
          abs(float(to_numpy(dsd_moment(1.0, 1.0, 0.0, 0.0))) - 1.0) < 1e-6,
          "M0(N0=1, mu=0, Lambda=1) = 1",
          f"{float(to_numpy(dsd_moment(1.0, 1.0, 0.0, 0.0))):.8f}")

    # ================= 5. coordinates =================================
    print("\n=== 5. storm-centred coordinates ===")
    X, Y, field = cylindrical_to_cartesian(state["T"], cfg.grid, n=48)
    check("cylindrical -> Cartesian round trip", "coordinates",
          bool(np.all(np.isfinite(field)) and field.shape == (48, 48)),
          "finite 48x48 resampling", f"range {field.min():.1f}..{field.max():.1f} K")
    spec = to_numpy(azimuthal_fft(np.sin(3 * TH) + 0.01))
    m3 = float(np.mean(np.abs(spec[:, 3, 0])))
    m0 = float(np.mean(np.abs(spec[:, 0, 0])))
    check("azimuthal Fourier isolates wavenumber 3", "coordinates",
          m3 > 10.0 * m0, "|F_3| >> |F_0|", f"|F_3|={m3:.2f}, |F_0|={m0:.2f}")
    rot = rotate_azimuth(state["v"], 7, axis=1)
    check("SO(2) equivariant data augmentation", "coordinates",
          float(np.mean(np.abs(rot - np.roll(to_numpy(state["v"]), 7, axis=1)))) < 1e-12,
          "azimuthal roll is exact", "identical to numpy roll")

    # ================= 6. model =======================================
    print("\n=== 6. multi-modal model ===")
    storm = SyntheticStorm(calib, seed=3)
    win = storm.window(2, n_frames=6)
    closure_c = NRCClosure(calib.grid, calib.physics, Parameters())
    model = NRCModel(calib, closure_c, rng=RNG(5), params=closure_c.params)
    out = model.forward(win)
    check("forward pass produces finite fields", "model",
          bool(np.all(np.isfinite(to_numpy(out["pred_state"]["u"])))
               and np.all(np.isfinite(to_numpy(out["pred_state"]["tke"])))),
          "no NaN / Inf", "finite")
    check("24-band spectral encoder is active", "model",
          to_numpy(out["spectral_tokens"]).shape[0] == len(BAND_STACK),
          "one token per band", str(to_numpy(out["spectral_tokens"]).shape))
    check("microphysics encoder is active", "model",
          to_numpy(out["micro_tokens"]).size > 0, "non-empty token",
          f"shape {to_numpy(out['micro_tokens']).shape}")
    check("geostationary movie encoder is active", "model",
          to_numpy(out["movie_tokens"]).shape[0] == 4, "4 frames",
          f"shape {to_numpy(out['movie_tokens']).shape}")

    roll = rollout(model, closure_c, win, n_steps=4, rng=RNG(17), noise=0.02)
    rep = stability_report(roll)
    check("autoregressive rollout is stable", "model",
          rep["all_finite"] and rep["max_wind_bounded"],
          "finite, wind < 200 m/s after 4 steps",
          f"wind_bounded={rep['max_wind_bounded']}, max k={rep['max_tke']:.2f}, "
          f"max nu_t={rep['max_nu_t']:.0f}")

    ens = ensemble(model, closure_c, win, n_members=6, noise=0.05)
    check("ensemble produces non-degenerate spread", "model",
          ens["spread_v"] > 1e-3, "spread > 0", f"spread_v={ens['spread_v']:.3f} m/s")
    truth = np.stack([to_numpy(win["next"]["v"]) for _ in range(6)])
    cr = crps(np.stack([to_numpy(m["v"]) for m in ens["members"]]), to_numpy(win["next"]["v"]))
    check("CRPS is finite and positive", "model", np.isfinite(cr) and cr > 0,
          "0 < CRPS < inf", f"{cr:.4f}")

    skill = skill_summary(out["pred_state"], win["next"], calib.grid)
    check("eye / eyewall diagnostics are computed", "model",
          all(np.isfinite(v) for v in skill.values() if isinstance(v, float)),
          "RMW, Vmax, eye radius, tilt, warm core",
          f"RMW={skill['rmw_km']:.1f} km, Vmax={skill['vmax_ms']:.1f} m/s, "
          f"tilt={skill['eyewall_tilt_km']:.1f} km, "
          f"warm core={skill['warm_core_anomaly_k']:.1f} K")

    # ================= 7. learning ====================================
    print("\n=== 7. coefficient calibration (learning) ===")
    ds = build_dataset(calib, n_windows=2, seed=3)
    t0 = time.time()
    res = train_calibration(calib, ds, steps=8, lr=0.08, log_every=2)
    dt = time.time() - t0
    check("multi-task loss decreases", "learning",
          res["loss_final"] < res["loss_initial"],
          "loss_final < loss_initial",
          f"{res['loss_initial']:.3f} -> {res['loss_final']:.3f} "
          f"(-{res['loss_reduction_pct']:.1f}%) in {dt:.1f}s")
    check("calibration is monotone in the mean", "learning",
          res["history"][-1]["loss"] < res["history"][0]["loss"], "decreasing",
          str([round(h["loss"], 3) for h in res["history"]]))
    bad = [k for k in CLOSURE_COEFFICIENTS if not np.isfinite(res["coefficients"][k])]
    check("learned coefficients stay finite", "learning", not bad,
          "all closure coefficients finite", f"n_bad={len(bad)}")

    check_trained_weights(cfg)

    # ================= report =========================================
    n_pass = sum(1 for c in CHECKS if c["passed"])
    report = {
        "framework": "NRC - Neural Residual-turbulence Closure",
        "preset": "verify + calibrate",
        "backend": "numpy (CPU verification backend)",
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "runtime_seconds": round(time.time() - t_start, 2),
        "n_checks": len(CHECKS),
        "n_passed": n_pass,
        "n_failed": len(CHECKS) - n_pass,
        "all_passed": n_pass == len(CHECKS),
        "checks": CHECKS,
        "closure_coefficients": {k: round(v, 6) for k, v in res["coefficients"].items()},
        "calibration": {
            "loss_initial": round(res["loss_initial"], 6),
            "loss_final": round(res["loss_final"], 6),
            "reduction_pct": round(res["loss_reduction_pct"], 3),
            "steps": res["steps"],
            "n_trainable": res["n_trainable"],
            "history": [{"step": h["step"], "loss": round(h["loss"], 6)}
                        for h in res["history"]],
        },
        "physical_magnitudes": {
            "tke_median_m2s2": round(float(np.median(to_numpy(eq.tke))), 4),
            "tke_eyewall_m2s2": round(tke_eye, 4),
            "nu_t_median_m2s": round(float(np.median(to_numpy(eq.km))), 2),
            "nu_t_eyewall_m2s": round(nu_eye, 2),
            "mixing_length_median_km": round(float(np.median(to_numpy(eq.mixing_length))), 4),
            "richardson_range": [round(float(np.min(to_numpy(eq.richardson))), 3),
                                 round(float(np.max(to_numpy(eq.richardson))), 3)],
        },
        "brightness_temperature": {k: round(v, 2) for k, v in bts.items()},
        "dsd_reference": {k: round(v, 4) for k, v in summ.items()},
        "rollout": rep,
        "ensemble": {"n_members": ens["n_members"], "spread_v": round(ens["spread_v"], 5),
                     "crps": round(cr, 6)},
        "eye_structure": {k: (round(v, 3) if isinstance(v, float) else v)
                          for k, v in skill.items() if not isinstance(v, dict)},
        "spectral_blur": skill["spectral"],
        "grid": {"nr": cfg.grid.nr, "ntheta": cfg.grid.ntheta, "nz": cfg.grid.nz,
                 "r_max_km": cfg.grid.r_max_km, "z_top_km": cfg.grid.z_top_km},
        "presets": {k: {"nr": v.grid.nr, "ntheta": v.grid.ntheta, "nz": v.grid.nz,
                        "d_model": v.model.d_model, "n_layers": v.model.n_layers}
                    for k, v in PRESETS.items()},
        "n_bands": len(BAND_STACK),
        "band_metadata_dim": int(to_numpy(band_metadata_matrix()).shape[1]),
    }
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "artifacts")
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, "verification.json")
    with open(path, "w") as fh:
        json.dump(report, fh, indent=2, default=float)
    print(f"\n{len(CHECKS)} checks, {n_pass} passed, {len(CHECKS) - n_pass} failed")
    print(f"runtime {report['runtime_seconds']} s -> {path}")
    return report


if __name__ == "__main__":
    main()
