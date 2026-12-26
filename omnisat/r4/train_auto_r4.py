"""Train & Evaluate Mode A: EarthDyn-NRC-Auto (ZERO WeatherNext 3 inputs at inference)."""
import json
import os
import sys
import time
from types import SimpleNamespace

import numpy as np
import torch
import torch.nn.functional as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from common import LEADS, QS, stations  # noqa: E402
import model as M  # noqa: E402
from core_r4 import EarthDynNet, pinball_loss  # noqa: E402
from batch_r4 import R4Bundle, load_dsd_train, make_batch, boot_diff, nz  # noqa: E402
from data_r4 import qc_obs, krige_5var, spatial_grad_pressure  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
SEEDS = (0,)


def build_continuous_traj(R, n_snap=45):
    """Sample n_snap continuous hourly timestamps across train period (July-Oct 2026) from 1,245-station obs+aux."""
    o = np.load(f"{ROOT}/data/obs.npz")
    ao = np.load(f"{ROOT}/data/r3/aux_obs.npz")
    h0 = int(o["h0"])
    good_aux = np.isfinite(ao["v"][..., 0]).mean(1) >= 0.5
    obs_all = qc_obs(np.concatenate([o["v"], ao["v"][good_aux]], 0))
    st_main = stations()
    aux = [x for x, g in zip(json.load(open(f"{ROOT}/aux_stations.json")), good_aux) if g]
    st_all = st_main + aux
    S0, S = len(st_main), len(st_all)

    lat = np.array([s["lat"] for s in st_all], np.float32)
    lon = np.array([s["lon"] for s in st_all], np.float32)
    elev = np.array([s["elev"] for s in st_all], np.float32)
    xyz = np.stack([np.cos(np.radians(lat)) * np.cos(np.radians(lon)),
                    np.cos(np.radians(lat)) * np.sin(np.radians(lon)),
                    np.sin(np.radians(lat))], 1) * 6371.0
    dist = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1)).astype(np.float32)
    d2 = dist.copy()
    d2[:, :S0][:, R.unseen] = 1e9
    np.fill_diagonal(d2, 1e9)
    nb = np.argsort(d2, 1)[:, :32]
    dk = np.take_along_axis(dist, nb, 1).astype(np.float32)

    # Train period hours: between min and max folk train hr, shifted to avoid exact duplicates
    hr_folk = set(((R.init // 3600) - h0).tolist())
    cands = [h for h in range(48, 2520, 41) if h not in hr_folk][:n_snap]
    hr = np.array(cands, dtype=int)
    inits = (hr + h0) * 3600
    N, L = len(hr), len(LEADS)

    obs_t0 = obs_all[:, hr].transpose(1, 0, 2)
    obs_m1 = obs_all[:, hr - 1].transpose(1, 0, 2)
    obs_m3 = obs_all[:, hr - 3].transpose(1, 0, 2)
    obs_m24 = obs_all[:, hr - 24].transpose(1, 0, 2)
    y_5var = np.stack([obs_all[:S0, hr + l].transpose(1, 0, 2) for l in LEADS], 2)

    oi_5var, oi_var, _, _ = krige_5var(obs_t0, elev, dist, nb[:S0], dk[:S0], np.zeros((N, S0), np.float32), None, None, S0)
    oi_5var_m3, _, _, _ = krige_5var(obs_m3, elev, dist, nb[:S0], dk[:S0], np.zeros((N, S0), np.float32), None, None, S0)
    oi_5var_m24, _, _, _ = krige_5var(obs_m24, elev, dist, nb[:S0], dk[:S0], np.zeros((N, S0), np.float32), None, None, S0)
    p_grad = spatial_grad_pressure(obs_t0[..., 4], lat, lon, nb[:S0], dk[:S0])

    nb0 = nb[:S0]
    T_nb, Td_nb, W_nb = obs_t0[:, nb0, 0], obs_t0[:, nb0, 1], obs_t0[:, nb0, 2]
    R_nb = np.log1p(np.maximum(obs_t0[:, nb0, 3], 0.0))
    P_nb = (obs_t0[:, nb0, 4] - 1013.25) / 15.0
    dT3_nb = (obs_t0[:, nb0, 0] - obs_m3[:, nb0, 0]) / 4.0
    dT24_nb = (obs_t0[:, nb0, 0] - obs_m24[:, nb0, 0]) / 6.0
    dP3_nb = (obs_t0[:, nb0, 4] - obs_m3[:, nb0, 4]) / 5.0
    g = lambda v: np.broadcast_to(v[None], (N, S0, 32))
    tok = nz(np.stack([
        np.zeros_like(T_nb), np.zeros_like(T_nb),
        (T_nb - oi_5var[:, :, 0:1]) / 3.0, np.isfinite(T_nb) * 1.0,
        (Td_nb - oi_5var[:, :, 1:2]) / 4.0, W_nb / 5.0, R_nb / 2.0, P_nb,
        dT3_nb, dT24_nb, dP3_nb,
        g(dk[:S0] / 200.0), g((lat[nb0] - lat[:S0, None]) / 2.0),
        g((lon[nb0] - lon[:S0, None]) * np.cos(np.radians(lat[:S0]))[:, None] / 2.0),
        g((elev[nb0] - elev[:S0, None]) / 500.0),
    ], -1)).astype(np.float16)

    own_true = nz(np.stack([
        obs_t0[:, :S0, 0] / 20.0, (obs_t0[:, :S0, 0] - obs_t0[:, :S0, 1]) / 10.0,
        obs_t0[:, :S0, 2] / 5.0, np.log1p(np.maximum(obs_t0[:, :S0, 3], 0.0)),
        (obs_t0[:, :S0, 4] - 1013.25) / 15.0, (obs_t0[:, :S0, 0] - obs_m1[:, :S0, 0]) / 2.0,
        (obs_t0[:, :S0, 0] - obs_m3[:, :S0, 0]) / 4.0, (obs_t0[:, :S0, 4] - obs_m3[:, :S0, 4]) / 5.0,
        np.isfinite(obs_t0[:, :S0, 0]) * 1.0, np.isfinite(obs_t0[:, :S0, 2]) * 1.0,
    ], -1))
    oi_state = nz(np.stack([
        oi_5var[:, :, 0] / 20.0, (oi_5var[:, :, 0] - oi_5var[:, :, 1]) / 10.0,
        oi_5var[:, :, 2] / 5.0, oi_5var[:, :, 3], (oi_5var[:, :, 4] - 1013.25) / 15.0,
        (oi_5var[:, :, 0] - oi_5var_m3[:, :, 0]) / 4.0, (oi_5var[:, :, 0] - oi_5var_m24[:, :, 0]) / 6.0,
        (oi_5var[:, :, 4] - oi_5var_m3[:, :, 4]) / 5.0,
    ], -1))

    T_all = obs_all[..., 0]
    yest_T = np.stack([T_all[:S0, hr + l - 24].T for l in LEADS], -1).astype(np.float32)
    nb16 = nb[:S0, :16]
    dk16 = dk[:S0, :16]
    dz16 = elev[nb16] - elev[:S0, None]
    oi_yest = np.zeros((N, S0, L), np.float32)
    for li, l in enumerate(LEADS):
        ty = T_all[:, hr + l - 24].T
        nb_v = ty[:, nb16] + 0.0055 * dz16[None]
        ok = np.isfinite(nb_v)
        w = np.exp(-dk16 / 100.0 - np.abs(dz16) / 500.0)[None] * ok
        oi_yest[:, :, li] = (np.nan_to_num(nb_v) * w).sum(-1) / np.maximum(w.sum(-1), 1e-6)

    vt = inits[:, None] + np.array(LEADS) * 3600
    solar = (vt[:, None, :] / 3600 % 24 + lat[:S0][None, :, None] * 0 + lon[:S0][None, :, None] / 15.0) / 24.0 * 2.0 * np.pi
    doy = np.broadcast_to(((vt[:, None, :] / 86400.0) % 365.25) / 365.25 * 2.0 * np.pi, solar.shape)

    T = SimpleNamespace(
        init=inits, split=np.array(["train"] * N), unseen=R.unseen, region=R.region,
        lat=lat[:S0], lon=lon[:S0], elev=elev[:S0], dk=dk[:S0],
        x=np.zeros((N, S0, L, 21), np.float32), own=np.zeros((N, S0, L, 8), np.float32),
        inno=np.zeros((N, S0), np.float32), wn=np.zeros((N, S0, L, 5), np.float32),
        y=y_5var[..., 0], wn_wind=np.zeros((N, S0, L), np.float32),
        y_5var=y_5var, obs_t0=obs_t0[:, :S0], oi_5var=oi_5var, oi_state=oi_state,
        oi_var=oi_var, inno_oi=np.zeros((N, S0), np.float32), inno_var=np.ones((N, S0), np.float32),
        p_grad=p_grad, own_true=own_true, tok=tok,
        c3d=np.zeros((N, S0, 8), np.float32), aero=np.zeros((N, S0, L, 9), np.float32),
        static_n=R.static_n, mot=np.zeros((N, S0, 3), np.float32), adv=np.zeros((N, S0, L, 4), np.float32),
        spec_phys=np.zeros((N, S0, 18), np.float32), sat=None,
        yest_T=yest_T, oi_yest_T=nz(oi_yest),
        cos_sol=(np.cos(solar) * np.cos(np.radians(lat[:S0]))[None, :, None]).astype(np.float32),
        sin_sol=np.sin(solar).astype(np.float32),
        doy_sc=np.stack([np.sin(doy), np.cos(doy)], -1).astype(np.float32),
    )
    ok = np.isfinite(T.y) & (~T.unseen[None, :, None])
    ix = np.stack(np.nonzero(ok), 1)
    print(f"Built continuous 5-var trajectory pretrain set: {N} snapshots, {len(ix)} trajectories")
    return T, ix


def step_loss(net, R, dsd, ix, flag, rng, step_idx, mask_sat=False):
    b = make_batch(R, ix, flag, mode="auto", mask_sat=mask_sat)
    out = net(b, mask_sat=mask_sat)
    y5 = torch.from_numpy(R.y_5var[ix[:, 0], ix[:, 1], ix[:, 2]])
    yT, yTd, yW, yR, yP = y5[:, 0], y5[:, 1], y5[:, 2], y5[:, 3], y5[:, 4]
    loss = pinball_loss(out["t2m_q"], yT).mean()
    mw = torch.isfinite(yW)
    if mw.any():
        loss = loss + 0.25 * F.smooth_l1_loss(out["wind"][mw], yW[mw], beta=0.5)
    mtd = torch.isfinite(yTd)
    if mtd.any():
        loss = loss + 0.08 * F.smooth_l1_loss(out["td"][mtd], yTd[mtd], beta=1.0)
    mr = torch.isfinite(yR)
    if mr.any():
        loss = loss + 0.15 * (
            F.binary_cross_entropy_with_logits(out["rain_logit"][mr], (yR[mr] > 0.1).float())
            + F.smooth_l1_loss(out["rain_log"][mr], torch.log1p(torch.clamp(yR[mr], min=0.0)))
        )
    mp = torch.isfinite(yP)
    if mp.any():
        loss = loss + 0.05 * F.smooth_l1_loss(out["pres"][mp], yP[mp], beta=1.0)

    if dsd is not None and (step_idx % 2 == 0):
        dix = rng.integers(0, len(dsd["sat"]), 96)
        dsat = torch.from_numpy(dsd["sat"][dix])
        dsp = torch.from_numpy(dsd["spec_phys"][dix])
        z_sat = net.spec_micro.encode_sat(dsat)
        dp = net.spec_micro.dsd_head(torch.cat([z_sat, dsp], 1))
        dr = torch.from_numpy(dsd["rain"][dix])
        dreg = torch.from_numpy(dsd["reg"][dix])
        dhas = torch.from_numpy(dsd["has"][dix])
        l_dsd = F.binary_cross_entropy_with_logits(dp[:, 0], dr)
        l_dsd = l_dsd + 0.5 * (F.smooth_l1_loss(dp[:, 1:], dreg, reduction="none") * dhas).sum() / (dhas.sum() + 1.0)
        loss = loss + 0.12 * l_dsd
    return loss


def predict_auto(net, R, ix, known):
    net.eval()
    preds = {"t2m_q": [], "wind": [], "td": [], "rain_log": [], "rain_logit": [], "pres": []}
    with torch.no_grad():
        for j in range(0, len(ix), 1024):
            sl = ix[j:j + 1024]
            out = net(make_batch(R, sl, np.full(len(sl), known), mode="auto"))
            for k in preds:
                preds[k].append(out[k].numpy())
    return {k: np.concatenate(v, 0) for k, v in preds.items()}


def auc(y, p):
    order = np.argsort(p)
    rank = np.empty(len(p))
    rank[order] = np.arange(1, len(p) + 1)
    n1 = y.sum()
    if n1 == 0 or n1 == len(y):
        return 0.5
    return float((rank[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * (len(y) - n1)))


def main():
    torch.set_num_threads(2)
    R = R4Bundle()
    dsd = load_dsd_train()
    T_traj, ix_traj = build_continuous_traj(R, n_snap=45)

    tr = R.index("train", "seen")
    va = R.index("val", "seen")
    yva = torch.from_numpy(R.y[va[:, 0], va[:, 1], va[:, 2]])
    yva_w = torch.from_numpy(R.y_5var[va[:, 0], va[:, 1], va[:, 2], 2])
    b0 = make_batch(R, va[:4], np.ones(4), mode="auto")
    nq, ntok, ns = b0["q"].shape[1], b0["tok"].shape[2], b0["static"].shape[1]

    test_ix = {t: R.index("test", w) for t, w in (("known", "seen"), ("unseen", "unseen"))}
    FLAG = {"known": 1.0, "unseen": 0.0}
    acc = {t: None for t in FLAG}
    val_p = {t: None for t in FLAG}

    for seed in SEEDS:
        torch.manual_seed(seed)
        rng = np.random.default_rng(seed)
        net = EarthDynNet(nq, ntok, ns, mode="auto", d=64)

        # Stage 1: Continuous 5-var trajectory pretraining (no sat/WN3)
        opt = torch.optim.AdamW(net.parameters(), lr=2.5e-3, weight_decay=0.03)
        bs = 512
        steps = len(ix_traj) // bs
        sch = torch.optim.lr_scheduler.OneCycleLR(opt, 2.5e-3, total_steps=4 * steps, pct_start=0.15)
        for ep in range(4):
            net.train()
            perm = rng.permutation(len(ix_traj))
            for j in range(steps):
                ix = ix_traj[perm[j * bs:(j + 1) * bs]]
                flag = (rng.random(bs) > 0.3).astype(np.float32)
                loss = step_loss(net, T_traj, None, ix, flag, rng, j, mask_sat=True)
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 3.0)
                opt.step()
                sch.step()

        # Stage 2: Joint Multi-Modal Dynamical Fine-Tuning (16-band sat + 3D cloud + aerosol + DSD)
        opt = torch.optim.AdamW(net.parameters(), lr=2.5e-3, weight_decay=0.04)
        bs = 512
        steps = len(tr) // bs
        epochs = 8
        sch = torch.optim.lr_scheduler.OneCycleLR(opt, 2.5e-3, total_steps=epochs * steps, pct_start=0.15)
        best, best_state = 1e9, None
        for ep in range(epochs):
            net.train()
            t0 = time.time()
            perm = rng.permutation(len(tr))
            for j in range(steps):
                ix = tr[perm[j * bs:(j + 1) * bs]]
                flag = (rng.random(bs) > 0.3).astype(np.float32)
                loss = step_loss(net, R, dsd, ix, flag, rng, j, mask_sat=False)
                opt.zero_grad()
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 3.0)
                opt.step()
                sch.step()
            pa = predict_auto(net, R, va, 1.0)
            pb = predict_auto(net, R, va, 0.0)
            va_t = 0.75 * pinball_loss(torch.from_numpy(pa["t2m_q"]), yva).mean().item() + 0.25 * pinball_loss(torch.from_numpy(pb["t2m_q"]), yva).mean().item()
            mw = torch.isfinite(yva_w)
            va_w = 0.75 * F.l1_loss(torch.from_numpy(pa["wind"])[mw], yva_w[mw]).item() + 0.25 * F.l1_loss(torch.from_numpy(pb["wind"])[mw], yva_w[mw]).item()
            score = 2.0 * va_t + 0.15 * va_w
            if score < best:
                best = score
                best_state = {k: v.clone() for k, v in net.state_dict().items()}
            print(f"auto seed={seed} ep={ep} val_t2m_crps={2*va_t:.4f} val_wind_mae={va_w:.4f} ({time.time()-t0:.1f}s)", flush=True)

        net.load_state_dict(best_state)
        torch.save(net.state_dict(), f"{HERE}/weights/auto_{seed}.pt")
        for t, f in FLAG.items():
            pt = predict_auto(net, R, test_ix[t], f)
            pv = predict_auto(net, R, va, f)
            if acc[t] is None:
                acc[t] = {k: v / len(SEEDS) for k, v in pt.items()}
                val_p[t] = {k: v / len(SEEDS) for k, v in pv.items()}
            else:
                for k in pt:
                    acc[t][k] += pt[k] / len(SEEDS)
                    val_p[t][k] += pv[k] / len(SEEDS)

    # Conformal shift for Auto T2m on val seen only
    out = {}
    dump = {}
    for t in FLAG:
        ix = test_ix[t]
        i, s, l = ix.T
        yT = R.y[i, s, l]
        y5 = R.y_5var[i, s, l]
        sh = np.stack([[np.quantile(yva.numpy()[va[:, 2] == li] - val_p[t]["t2m_q"][va[:, 2] == li, k], q)
                        for k, q in enumerate(QS)] for li in range(len(LEADS))]).astype(np.float32)
        q_auto = np.sort(acc[t]["t2m_q"] + sh[l], 1).astype(np.float32)
        q_wn3 = R.wn[i, s, l]
        c_auto = M.crps(q_auto, yT)
        c_wn3 = M.crps(q_wn3, yT)

        # Wind10m vs WN3 Wind10m
        w_true = y5[:, 2]
        w_auto = acc[t]["wind"]
        w_wn3 = R.wn_wind[i, s, l]
        mw = np.isfinite(w_true) & np.isfinite(w_wn3)

        # Rain AUC
        r_true = y5[:, 3]
        mr = np.isfinite(r_true)
        rain_auc = auc((r_true[mr] > 0.1).astype(int), acc[t]["rain_logit"][mr])

        groups = {"all": np.ones(len(yT), bool), **{f"lead{v}": l == k for k, v in enumerate(LEADS)}}
        res_t = {}
        for g, m in groups.items():
            mw_g = m & mw
            res_t[g] = {
                "n": int(m.sum()),
                "t2m_crps": {"auto": round(float(c_auto[m].mean()), 4), "wn3": round(float(c_wn3[m].mean()), 4)},
                "t2m_diff_ci": boot_diff(c_auto[m], c_wn3[m], i[m]),
                "wind_mae": {"auto": round(float(np.abs(w_auto[mw_g] - w_true[mw_g]).mean()), 4),
                             "wn3": round(float(np.abs(w_wn3[mw_g] - w_true[mw_g]).mean()), 4)},
                "wind_diff_ci": boot_diff(np.abs(w_auto[mw_g] - w_true[mw_g]), np.abs(w_wn3[mw_g] - w_true[mw_g]), i[mw_g]),
            }
        res_t["all"]["rain_auc"] = round(rain_auc, 4)
        res_t["all"]["td_mae"] = round(float(np.nanmean(np.abs(acc[t]["td"] - y5[:, 1]))), 4)
        res_t["all"]["pres_mae"] = round(float(np.nanmean(np.abs(acc[t]["pres"] - y5[:, 4]))), 4)
        out[t] = res_t
        dump[f"{t}_t2m_q"] = q_auto
        dump[f"{t}_wind"] = acc[t]["wind"]
        dump[f"{t}_rain_logit"] = acc[t]["rain_logit"]
        dump[f"{t}_pres"] = acc[t]["pres"]
        print(f"\n=== EarthDyn-NRC-Auto (ZERO WN3) [{t}] ===")
        for g in ("all", "lead1", "lead6", "lead12", "lead24"):
            print(" ", g, res_t[g])

    np.savez_compressed(f"{HERE}/results/auto_predictions.npz", **dump)
    json.dump(out, open(f"{HERE}/results/auto_r4.json", "w"), indent=2)


if __name__ == "__main__":
    main()
