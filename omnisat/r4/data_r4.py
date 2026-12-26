"""Unified Multi-Modal Dataset & Continuous Physics-Informed Spatial Field Operator (PI-SFO) for OMNI-4 (EarthDyn-NRC)."""
import gc
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import LEADS, stations  # noqa: E402
import model as M  # noqa: E402
import model3 as M3  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
K = 32
nz = lambda a: np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)


def qc_obs(v):
    """Apply strict physical range QC to 5-variable ASOS observations: [T, Td, Wind, Precip, Pressure]."""
    out = v.copy().astype(np.float32)
    T, Td, W, R, P = out[..., 0], out[..., 1], out[..., 2], out[..., 3], out[..., 4]
    T[(T < -55) | (T > 55)] = np.nan
    Td[(Td < -65) | (Td > 45) | (Td > T + 2.5)] = np.nan
    W[(W < 0) | (W > 75)] = np.nan
    R[(R < 0) | (R > 200)] = np.nan
    P[(P < 890) | (P > 1055)] = np.nan
    out[..., 0], out[..., 1], out[..., 2], out[..., 3], out[..., 4] = T, Td, W, R, P
    return out


def spatial_grad_pressure(P_all, lat, lon, nb, dk):
    """Compute local baroclinic pressure gradient (dP/dx, dP/dy in hPa / 100km), grad magnitude, and deficit."""
    S0 = nb.shape[0]
    dx = (lon[nb] - lon[:S0, None]) * np.cos(np.radians(lat[:S0, None])) * 111.32
    dy = (lat[nb] - lat[:S0, None]) * 111.32
    P_nb = P_all[:, nb]
    ok = np.isfinite(P_nb)
    w = np.exp(-dk[:S0] / 180.0)[None] * ok
    P_mean = (np.nan_to_num(P_nb) * w).sum(-1) / np.maximum(w.sum(-1), 1e-6)
    dP = np.nan_to_num(P_nb - P_mean[:, :, None])
    denom_x = (w * dx[None] ** 2).sum(-1) + 1e3
    denom_y = (w * dy[None] ** 2).sum(-1) + 1e3
    gpx = (w * dP * dx[None]).sum(-1) / denom_x * 100.0
    gpy = (w * dP * dy[None]).sum(-1) / denom_y * 100.0
    grad_mag = np.hypot(gpx, gpy)
    w_bg = np.exp(-dk[:S0] / 350.0)[None] * ok
    P_bg = (np.nan_to_num(P_nb) * w_bg).sum(-1) / np.maximum(w_bg.sum(-1), 1e-6)
    p_def = np.where(np.isfinite(P_all[:, :S0]), P_all[:, :S0] - P_bg, P_mean - P_bg)
    return nz(np.stack([P_mean - 1013.25, gpx, gpy, grad_mag, p_def], -1))


def krige_5var(obs_t, elev, dist, nb, dk, c3d_prob, wn_prev=None, unseen=None, S0=217):
    """Continuous Physics-Informed Spatial Field Operator (PI-SFO) at t0 over the 1,245-station dense network."""
    N = obs_t.shape[0]
    gamma_T = 0.0065 - 0.0020 * np.clip(c3d_prob, 0.0, 1.0)
    gamma_Td = 0.0018

    dz = elev[nb] - elev[:S0, None]
    B = np.exp(-dist[nb[:, :, None], nb[:, None]] / 120.0 - np.abs(elev[nb][:, :, None] - elev[nb][:, None]) / 500.0)
    b = np.exp(-dk[:S0] / 120.0 - np.abs(dz) / 500.0)
    eye = np.eye(K, dtype=np.float32)

    out_fields = np.zeros((N, S0, 5), np.float32)
    out_var = np.zeros((N, S0, 2), np.float32)

    for v_idx in range(5):
        val_nb = obs_t[:, nb, v_idx]
        if v_idx == 0:
            val_nb = val_nb + gamma_T[:, :, None] * dz[None]
        elif v_idx == 1:
            val_nb = val_nb + gamma_Td * dz[None]
        elif v_idx == 3:
            val_nb = np.log1p(np.maximum(val_nb, 0.0))

        if v_idx == 0:
            for i in range(N):
                ok = np.isfinite(val_nb[i])
                w_loc = b * ok
                mu_loc = (w_loc * np.nan_to_num(val_nb[i])).sum(1) / np.maximum(w_loc.sum(1), 1e-6)
                anom = np.where(ok, val_nb[i] - mu_loc[:, None], 0.0)
                A = B * (ok[:, :, None] & ok[:, None]) + eye * np.where(ok, 0.25, 1.0)[:, :, None]
                w = np.linalg.solve(A, (b * ok)[..., None])[..., 0]
                out_fields[i, :, 0] = mu_loc + (w * anom).sum(1)
                out_var[i, :, 0] = np.clip(1.0 - (w * b * ok).sum(1), 0.0, 1.0)
        else:
            ok = np.isfinite(val_nb)
            Ls = 150.0 if v_idx == 4 else (90.0 if v_idx == 2 else 60.0)
            w = np.exp(-dk[:S0] / Ls - np.abs(dz) / (800.0 if v_idx == 4 else 500.0))[None] * ok
            out_fields[:, :, v_idx] = (np.nan_to_num(val_nb) * w).sum(-1) / np.maximum(w.sum(-1), 1e-6)

    ok_T = np.isfinite(obs_t[:, nb, 0])
    d_valid = np.where(ok_T, dk[:S0][None], 1e4).min(-1)
    out_var[:, :, 1] = np.clip(d_valid / 200.0, 0.0, 3.0)

    inno_oi = np.zeros((N, S0), np.float32)
    inno_var = np.ones((N, S0), np.float32)
    if wn_prev is not None and unseen is not None:
        inno_seen = np.full((N, obs_t.shape[1]), np.nan, np.float32)
        seen_mask = ~unseen
        inno_seen[:, :S0][:, seen_mask] = obs_t[:, :S0, 0][:, seen_mask] - wn_prev[:, seen_mask]
        ni = inno_seen[:, nb]
        B_i = np.exp(-dist[nb[:, :, None], nb[:, None]] / 150.0 - np.abs(elev[nb][:, :, None] - elev[nb][:, None]) / 600.0)
        b_i = np.exp(-dk[:S0] / 150.0 - np.abs(dz) / 600.0)
        for i in range(N):
            ok = np.isfinite(ni[i])
            A = B_i * (ok[:, :, None] & ok[:, None]) + eye * np.where(ok, 0.35, 1.0)[:, :, None]
            w = np.linalg.solve(A, (b_i * ok)[..., None])[..., 0]
            inno_oi[i] = (w * np.nan_to_num(ni[i])).sum(1)
            inno_var[i] = np.clip(1.0 - (w * b_i * ok).sum(1), 0.0, 1.0)
    return nz(out_fields), nz(out_var), nz(inno_oi), nz(inno_var)


def spectral_physics_chunked(sat_int8):
    """Memory-lean spectral + vortex physics extraction [N, S0, 18] from sat [N, S0, 33, 16, 16]."""
    N, S0 = sat_int8.shape[:2]
    out = np.zeros((N, S0, 18), np.float32)
    for i in range(0, N, 16):
        s = sat_int8[i:i + 16].astype(np.float32) / 25.0
        c = s[:, :, :16, 7:9, 7:9].mean((-1, -2))
        dc = s[:, :, 16:32, 7:9, 7:9].mean((-1, -2))
        pm = s[:, :, :16].mean((-1, -2))
        ps = s[:, :, :16].std((-1, -2))
        b13 = s[:, :, 12]
        gx = 0.5 * (b13[..., 1:-1, 2:] - b13[..., 1:-1, :-2])
        gy = 0.5 * (b13[..., 2:, 1:-1] - b13[..., :-2, 1:-1])
        lap = b13[..., 1:-1, 2:] + b13[..., 1:-1, :-2] + b13[..., 2:, 1:-1] + b13[..., :-2, 1:-1] - 4 * b13[..., 1:-1, 1:-1]
        grad_c = np.hypot(gx[..., 6:8, 6:8], gy[..., 6:8, 6:8]).mean((-1, -2))
        lap_c = lap[..., 6:8, 6:8].mean((-1, -2))
        eye_score = pm[:, :, 12] - c[:, :, 12]
        out[i:i + 16] = nz(np.stack([
            c[:, :, 12], dc[:, :, 12], pm[:, :, 12], ps[:, :, 12],
            c[:, :, 7], dc[:, :, 7], ps[:, :, 7],
            c[:, :, 12] - c[:, :, 14],
            c[:, :, 7] - c[:, :, 12],
            c[:, :, 8] - c[:, :, 9],
            c[:, :, 6] - c[:, :, 12],
            c[:, :, 10] - c[:, :, 12],
            c[:, :, 15] - c[:, :, 12],
            grad_c, lap_c, eye_score,
            c[:, :, 0], s[:, :, 32, 7, 7],
        ], -1))
    return out


def motion_chunked(sat_int8):
    """Compute motion and advective cooling using minimal memory."""
    N, S0 = sat_int8.shape[:2]
    mot = np.zeros((N, S0, 3), np.float32)
    adv = np.zeros((N, S0, len(LEADS), 4), np.float32)
    for i in range(0, N, 24):
        sl = slice(i, i + 24)
        s = sat_int8[sl]
        b13 = s[:, :, 12].astype(np.float32) / 25.0 * 30.0 + 270.0
        old = b13 - s[:, :, 28].astype(np.float32) / 25.0 * 8.0
        raw = np.zeros((len(s), S0, 2, 13, 16, 16), np.float16)
        raw[:, :, 0, 12], raw[:, :, 1, 12] = b13, old
        raw[:, :, :, 12][np.broadcast_to((s[:, :, 32] == 0)[:, :, None], raw[:, :, :, 12].shape)] = np.nan
        mot[sl], adv[sl] = M3.motion(raw)
    return mot, adv


def build_folk_r4(folk_dir="/tmp/folk", out_path=f"{HERE}/data/r4_folk_bundle.npz"):
    a, b = np.load(f"{folk_dir}/trainval_inputs.npz"), np.load(f"{folk_dir}/test_inputs.npz")
    keys = ("x", "own", "wn", "y", "inno", "c3d", "aero", "init", "split")
    D = {k: np.concatenate([a[k], b[k]]) for k in keys}
    sat = np.concatenate([a["sat"], b["sat"]])
    static_raw = b["static"].astype(np.float32)
    unseen_eval = b["unseen"]
    region_eval = b["region"]
    del a, b
    gc.collect()

    st_main = stations()
    S0 = len(st_main)
    aux = json.load(open(f"{ROOT}/aux_stations.json"))
    o = np.load(f"{ROOT}/data/obs.npz")
    ao = np.load(f"{ROOT}/data/r3/aux_obs.npz")
    h0 = int(o["h0"])
    good_aux = np.isfinite(ao["v"][..., 0]).mean(1) >= 0.5
    aux_f = [x for x, g in zip(aux, good_aux) if g]
    st_all = st_main + aux_f
    S = len(st_all)

    obs_all = qc_obs(np.concatenate([o["v"], ao["v"][good_aux]], 0))
    del o, ao
    gc.collect()

    lat = np.array([s["lat"] for s in st_all], np.float32)
    lon = np.array([s["lon"] for s in st_all], np.float32)
    elev = np.array([s["elev"] for s in st_all], np.float32)

    xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                    np.cos(np.radians(lat)) * np.sin(np.radians(lon)),
                    np.sin(np.radians(lat))], 1) * 6371.0
    dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1)).astype(np.float32)
    d2 = dist.copy()
    d2[:, :S0][:, unseen_eval] = 1e9
    np.fill_diagonal(d2, 1e9)
    nb = np.argsort(d2, 1)[:, :K]
    dk = np.take_along_axis(dist, nb, 1).astype(np.float32)
    del d2, xyz

    inits, splits = D["init"], D["split"]
    N, L = len(inits), len(LEADS)
    hr = (inits // 3600 - h0).astype(int)

    wn_prev = np.full((N, S0), np.nan, np.float32)
    wn_wind = np.full((N, S0, L), np.nan, np.float32)
    wn_cloud = np.full((N, S0, L), np.nan, np.float32)
    for i, (sp, e) in enumerate(zip(splits, inits)):
        w = np.load(f"{folk_dir}/wn3/{sp}_{int(e)}.npz")
        wn_prev[i] = w["t_prev"]
        wn_wind[i] = w["wind"]
        wn_cloud[i] = w["cloud"]

    obs_t0 = obs_all[:, hr].transpose(1, 0, 2)
    obs_m1 = obs_all[:, hr - 1].transpose(1, 0, 2)
    obs_m3 = obs_all[:, hr - 3].transpose(1, 0, 2)
    obs_m24 = obs_all[:, hr - 24].transpose(1, 0, 2)
    y_5var = np.stack([obs_all[:S0, hr + l].transpose(1, 0, 2) for l in LEADS], 2)
    del obs_all
    gc.collect()

    c3d = D["c3d"].astype(np.float32)
    c3d_prob = np.clip(c3d[:, :, 3] * 5.0, 0.0, 1.0)

    oi_5var, oi_var, inno_oi, inno_var = krige_5var(obs_t0, elev, dist, nb[:S0], dk[:S0], c3d_prob, wn_prev, unseen_eval, S0)
    oi_5var_m3, _, _, _ = krige_5var(obs_m3, elev, dist, nb[:S0], dk[:S0], c3d_prob, None, None, S0)
    oi_5var_m24, _, _, _ = krige_5var(obs_m24, elev, dist, nb[:S0], dk[:S0], c3d_prob, None, None, S0)
    p_grad = spatial_grad_pressure(obs_t0[..., 4], lat, lon, nb[:S0], dk[:S0])
    del dist
    gc.collect()

    inno_all = np.full((N, S), np.nan, np.float32)
    inno_all[:, :S0][:, ~unseen_eval] = obs_t0[:, :S0, 0][:, ~unseen_eval] - wn_prev[:, ~unseen_eval]
    nb0 = nb[:S0]
    ni = inno_all[:, nb0]
    T_nb = obs_t0[:, nb0, 0]
    Td_nb = obs_t0[:, nb0, 1]
    W_nb = obs_t0[:, nb0, 2]
    R_nb = np.log1p(np.maximum(obs_t0[:, nb0, 3], 0.0))
    P_nb = (obs_t0[:, nb0, 4] - 1013.25) / 15.0
    dT3_nb = (obs_t0[:, nb0, 0] - obs_m3[:, nb0, 0]) / 4.0
    dT24_nb = (obs_t0[:, nb0, 0] - obs_m24[:, nb0, 0]) / 6.0
    dP3_nb = (obs_t0[:, nb0, 4] - obs_m3[:, nb0, 4]) / 5.0
    g = lambda v: np.broadcast_to(v[None], (N, S0, K))
    tok = nz(np.stack([
        ni / 3.0, np.isfinite(ni) * 1.0,
        (T_nb - oi_5var[:, :, 0:1]) / 3.0,
        np.isfinite(T_nb) * 1.0,
        (Td_nb - oi_5var[:, :, 1:2]) / 4.0,
        W_nb / 5.0,
        R_nb / 2.0,
        P_nb,
        dT3_nb,
        dT24_nb,
        dP3_nb,
        g(dk[:S0] / 200.0),
        g((lat[nb0] - lat[:S0, None]) / 2.0),
        g((lon[nb0] - lon[:S0, None]) * np.cos(np.radians(lat[:S0]))[:, None] / 2.0),
        g((elev[nb0] - elev[:S0, None]) / 500.0),
    ], -1)).astype(np.float16)

    mot, adv = motion_chunked(sat)
    spec_phys = spectral_physics_chunked(sat)

    own_true = nz(np.stack([
        obs_t0[:, :S0, 0] / 20.0,
        (obs_t0[:, :S0, 0] - obs_t0[:, :S0, 1]) / 10.0,
        obs_t0[:, :S0, 2] / 5.0,
        np.log1p(np.maximum(obs_t0[:, :S0, 3], 0.0)),
        (obs_t0[:, :S0, 4] - 1013.25) / 15.0,
        (obs_t0[:, :S0, 0] - obs_m1[:, :S0, 0]) / 2.0,
        (obs_t0[:, :S0, 0] - obs_m3[:, :S0, 0]) / 4.0,
        (obs_t0[:, :S0, 4] - obs_m3[:, :S0, 4]) / 5.0,
        np.isfinite(obs_t0[:, :S0, 0]) * 1.0,
        np.isfinite(obs_t0[:, :S0, 2]) * 1.0,
    ], -1))

    oi_state = nz(np.stack([
        oi_5var[:, :, 0] / 20.0,
        (oi_5var[:, :, 0] - oi_5var[:, :, 1]) / 10.0,
        oi_5var[:, :, 2] / 5.0,
        oi_5var[:, :, 3],
        (oi_5var[:, :, 4] - 1013.25) / 15.0,
        (oi_5var[:, :, 0] - oi_5var_m3[:, :, 0]) / 4.0,
        (oi_5var[:, :, 0] - oi_5var_m24[:, :, 0]) / 6.0,
        (oi_5var[:, :, 4] - oi_5var_m3[:, :, 4]) / 5.0,
    ], -1))

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    # Note: sat is stored in /tmp/folk (or reconstructed), so r4_folk_bundle.npz stays compact (~40MB) without duplicating 200MB sat!
    np.savez_compressed(
        out_path,
        init=inits, split=splits, unseen=unseen_eval, region=region_eval,
        lat=lat[:S0], lon=lon[:S0], elev=elev[:S0], dk=dk[:S0],
        x=D["x"], own=D["own"], inno=D["inno"], wn=D["wn"], y=D["y"],
        wn_prev=wn_prev, wn_wind=wn_wind, wn_cloud=wn_cloud,
        y_5var=y_5var, obs_t0=obs_t0[:, :S0], obs_m24=obs_m24[:, :S0],
        oi_5var=oi_5var, oi_state=oi_state, oi_var=oi_var,
        inno_oi=inno_oi, inno_var=inno_var, p_grad=p_grad,
        own_true=own_true, tok=tok,
        c3d=c3d, aero=D["aero"], static=static_raw,
        mot=mot, adv=adv, spec_phys=spec_phys,
    )
    print(f"Built {out_path}: N={N}, S0={S0}, dense_S={S}, size={os.path.getsize(out_path)/1e6:.2f} MB")
    tr = splits == "train"
    u = unseen_eval
    m = np.isfinite(obs_t0[tr][:, :S0][:, u, 0])
    print("Train unseen t0 PI-SFO T2m MAE:", round(float(np.abs(obs_t0[tr][:, :S0][:, u, 0][m] - oi_5var[tr][:, u, 0][m]).mean()), 4),
          "Wind10m MAE:", round(float(np.abs(np.nan_to_num(obs_t0[tr][:, :S0][:, u, 2][m]) - oi_5var[tr][:, u, 2][m]).mean()), 4),
          "Pres MAE:", round(float(np.nanmean(np.abs(obs_t0[tr][:, :S0][:, u, 4] - oi_5var[tr][:, u, 4]))), 4))


if __name__ == "__main__":
    build_folk_r4()
