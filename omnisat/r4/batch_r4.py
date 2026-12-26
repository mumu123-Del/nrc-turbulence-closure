"""Shared batch constructor, continuous trajectory sampler, DSD microphysics sampler, and evaluation metrics for OMNI-4."""
import json
import os
import sys

import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import LEADS, QS, stations  # noqa: E402
import model as M  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
nz = lambda a: np.nan_to_num(a, nan=0.0, posinf=0.0, neginf=0.0).astype(np.float32)


def load_folk_sat(folk_dir="/tmp/folk"):
    a = np.load(f"{folk_dir}/trainval_inputs.npz")
    b = np.load(f"{folk_dir}/test_inputs.npz")
    return np.concatenate([a["sat"], b["sat"]])


def load_dsd_train():
    d = np.load(f"{ROOT}/data/dsd.npz")
    x = d["train_x"].astype(np.float32)
    y = d["train_y"].astype(np.float32)
    x = x.reshape(-1, 16, 16, 2, 16, 2).mean((3, 5))  # [1200, 16, 16, 16]
    y = y.reshape(-1, 3)
    ok = np.isfinite(x[:, 12]).all((1, 2)) & np.isfinite(y[:, 0])
    x, y = x[ok], y[ok]
    now = np.concatenate([x[:, :6], (x[:, 6:] - 270.0) / 30.0], 1)
    sat = nz(np.concatenate([now, np.zeros_like(now), np.ones_like(now[:, :1])], 1))
    sat = np.clip(sat, -5.0, 5.0)
    # Build matching 18-dim spec_phys from 33-ch sat
    from data_r4 import spectral_physics_chunked
    spec_phys = spectral_physics_chunked((sat * 25.0).astype(np.int8)[:, None])[:, 0]
    rain = (y[:, 0] > 0.1).astype(np.float32)
    mu = np.nanmean(y[:, 1:], 0)
    sd = np.nanstd(y[:, 1:], 0) + 1e-6
    reg = np.nan_to_num((y[:, 1:] - mu) / sd).astype(np.float32)
    has = np.isfinite(y[:, 1:]).astype(np.float32)
    return dict(sat=sat, spec_phys=spec_phys, rain=rain, reg=reg, has=has, mu=mu, sd=sd)


class R4Bundle:
    """In-memory accessor for r4_folk_bundle.npz + folk sat + causal yesterday same-hour T."""

    def __init__(self, bundle_path=f"{HERE}/data/r4_folk_bundle.npz", folk_dir="/tmp/folk", with_sat=True):
        z = np.load(bundle_path)
        for k in z.files:
            setattr(self, k, z[k])
        self.S0 = len(self.lat)
        self.N = len(self.init)
        self.L = len(LEADS)
        self.sat = load_folk_sat(folk_dir) if with_sat else None
        # Normalize static
        st = self.static.astype(np.float32)
        self.static_n = nz((st - np.nanmean(st, 0)) / (np.nanstd(st, 0) + 1e-6))
        # Causal same-hour-yesterday T: obs[:, hr + l - 24, 0] and neighbor-kriged fallback
        o = np.load(f"{ROOT}/data/obs.npz")
        h0 = int(o["h0"])
        hr = (self.init // 3600 - h0).astype(int)
        T = o["v"][..., 0]
        T[(T < -55) | (T > 55)] = np.nan
        self.yest_T = np.stack([T[:, hr + l - 24].T for l in LEADS], -1).astype(np.float32)  # [N, S0, L]
        # Simple causal neighbor average for yest_T (from seen stations only if unseen)
        ao = np.load(f"{ROOT}/data/r3/aux_obs.npz")
        good_aux = np.isfinite(ao["v"][..., 0]).mean(1) >= 0.5
        T_all = np.concatenate([T, np.where((ao["v"][good_aux, :, 0] > -55) & (ao["v"][good_aux, :, 0] < 55), ao["v"][good_aux, :, 0], np.nan)], 0)
        st_main = stations()
        aux = [x for x, g in zip(json.load(open(f"{ROOT}/aux_stations.json")), good_aux) if g]
        elev = np.array([s["elev"] for s in st_main + aux], np.float32)
        lat = np.array([s["lat"] for s in st_main + aux], np.float32)
        lon = np.array([s["lon"] for s in st_main + aux], np.float32)
        xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                        np.cos(np.radians(lat)) * np.sin(np.radians(lon)),
                        np.sin(np.radians(lat))], 1) * 6371.0
        dist = np.sqrt(((xyz[:self.S0, None] - xyz[None]) ** 2).sum(-1))
        dist[:, :self.S0][:, self.unseen] = 1e9
        np.fill_diagonal(dist, 1e9)
        nb = np.argsort(dist, 1)[:, :16]
        dk = np.take_along_axis(dist, nb, 1)
        dz = elev[nb] - elev[:self.S0, None]
        oi_yest = np.zeros((self.N, self.S0, self.L), np.float32)
        for li, l in enumerate(LEADS):
            ty = T_all[:, hr + l - 24].T  # [N, S]
            nb_v = ty[:, nb] + 0.0055 * dz[None]
            ok = np.isfinite(nb_v)
            w = np.exp(-dk / 100.0 - np.abs(dz) / 500.0)[None] * ok
            oi_yest[:, :, li] = (np.nan_to_num(nb_v) * w).sum(-1) / np.maximum(w.sum(-1), 1e-6)
        self.oi_yest_T = nz(oi_yest)

        # Solar geometry cos(zenith) at valid time vt = init + lead*3600
        vt = self.init[:, None] + np.array(LEADS) * 3600
        solar = (vt[:, None, :] / 3600 % 24 + self.lon[None, :, None] / 15.0) / 24.0 * 2.0 * np.pi
        doy = np.broadcast_to(((vt[:, None, :] / 86400.0) % 365.25) / 365.25 * 2.0 * np.pi, solar.shape)
        self.cos_sol = np.cos(solar).astype(np.float32) * np.cos(np.radians(self.lat))[None, :, None]
        self.sin_sol = np.sin(solar).astype(np.float32)
        self.doy_sc = np.stack([np.sin(doy), np.cos(doy)], -1).astype(np.float32)

    def index(self, split, who):
        ok = np.isfinite(self.y) & (self.split == split)[:, None, None] & np.isfinite(self.wn).all(-1)
        sel = ~self.unseen if who == "seen" else self.unseen
        return np.stack(np.nonzero(ok & sel[None, :, None]), 1)


def make_batch(R, ix, flag, mode="coupled", mask_sat=False):
    i, s, l = ix[:, 0], ix[:, 1], ix[:, 2]
    B = len(ix)
    f = flag.astype(np.float32)[:, None]
    t = lambda a: torch.from_numpy(np.ascontiguousarray(a, dtype=np.float32))

    # Build query vector: strictly NO WN3 features if mode == "auto"!
    lead_oh = np.eye(4, dtype=np.float32)[l]
    # Pure meteorological/spatial/orbital query
    const_geo = np.stack([
        R.lat[s] / 45.0,
        np.cos(np.radians(R.lon[s])),
        np.sin(np.radians(R.lon[s])),
        R.elev[s] / 1000.0,
        (R.region[s] == "asia").astype(np.float32),
        R.sin_sol[i, s, l],
        R.cos_sol[i, s, l],
        R.doy_sc[i, s, l, 0],
        R.doy_sc[i, s, l, 1],
    ], 1)

    oi_s = R.oi_state[i, s]
    own_t = R.own_true[i, s] * f
    yest_t = nz(R.yest_T[i, s, l])[:, None]
    has_yest = (np.isfinite(R.yest_T[i, s, l]) * 1.0)[:, None]
    oi_yest = R.oi_yest_T[i, s, l][:, None]

    if mode == "coupled":
        q = np.concatenate([
            R.x[i, s, l],
            R.own[i, s, l] * f,
            own_t,
            oi_s,
            R.p_grad[i, s],
            (oi_yest - R.wn[i, s, l, 2:3]) / 5.0,
            f,
            R.inno_oi[i, s][:, None] / 3.0,
            R.inno_var[i, s][:, None],
            R.oi_var[i, s],
            R.mot[i, s],
            R.adv[i, s, l],
        ], 1)
    else:
        q = np.concatenate([
            const_geo,
            lead_oh,
            own_t,
            oi_s,
            R.p_grad[i, s],
            (oi_yest - R.oi_5var[i, s, 0:1]) / 5.0,
            f,
            R.oi_var[i, s],
            R.mot[i, s],
            R.adv[i, s, l],
        ], 1)

    has_sat = (R.sat is not None) and (not mask_sat)
    if has_sat:
        sat_arr = R.sat[i, s].astype(np.float32) / 25.0
        has_sat_flag = np.ones(B, dtype=bool)
    else:
        sat_arr = np.zeros((B, 33, 16, 16), dtype=np.float32)
        has_sat_flag = np.zeros(B, dtype=bool)

    t_td = np.maximum(R.oi_5var[i, s, 0] - R.oi_5var[i, s, 1], 0.0)[:, None] / 10.0
    wind0 = np.where(flag > 0.5, R.own_true[i, s, 2] * 5.0, R.oi_5var[i, s, 2])[:, None]

    return dict(
        q=t(q),
        tok=t(R.tok[i, s]),
        d=t(R.dk[s]),
        sat=t(sat_arr),
        has_sat=torch.from_numpy(has_sat_flag),
        spec_phys=t(R.spec_phys[i, s]),
        c3d=t(R.c3d[i, s]),
        aero=t(R.aero[i, s, l]),
        static=t(R.static_n[s]),
        mot=t(R.mot[i, s]),
        p_grad=t(R.p_grad[i, s]),
        oi_5var=t(R.oi_5var[i, s]),
        oi_var=t(R.oi_var[i, s]),
        inno_var=t(R.inno_var[i, s][:, None]),
        lead_oh=t(lead_oh),
        flag=t(f),
        t_td=t(t_td),
        cos_sol=t(R.cos_sol[i, s, l][:, None]),
        wind0=t(wind0),
        obs_t0_T=t(nz(R.obs_t0[i, s, 0])[:, None]),
        obs_t0_W=t(nz(R.obs_t0[i, s, 2])[:, None]),
        yest_T=t(yest_t),
        has_yest_T=t(has_yest),
        oi_yest_T=t(oi_yest),
        inno=t(R.inno[i, s][:, None] * f),
        inno_oi=t(R.inno_oi[i, s][:, None]),
        wn=t(R.wn[i, s, l]),
        wn_wind=t(R.wn_wind[i, s, l][:, None]),
    )


def eval_crps_ci(mods, y, init_ids):
    c = {k: M.crps(v, y) for k, v in mods.items()}
    return c


def boot_diff(a, b, init_ids):
    d = a - b
    lo, hi = M.boot(d, init_ids)
    return [round(float(d.mean()), 4), round(float(lo), 4), round(float(hi), 4)]
