"""Core Physics-Informed Neural Dynamical Modules for OMNI-4 (EarthDyn-NRC)."""
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

QS = (0.1, 0.25, 0.5, 0.75, 0.9)
QT = torch.tensor(QS, dtype=torch.float32)


def pinball_loss(q, y):
    e = y[:, None] - q
    return torch.maximum(QT.to(q.device) * e, (QT.to(q.device) - 1.0) * e).mean(1)


class Spec3DMicroEncoder(nn.Module):
    """
    Jointly trained 16-band Geostationary + 3D Cloud + Aerosol + DSD Microphysics Encoder.
    Computes spatial curl/gradient/Laplacian on B13/B08 inside the forward pass, predicts
    latent Raindrop Size Distribution parameters (p_rain, Dm, log10Nw), and evaluates
    explicit differentiable physical radiative/evaporative/latent closure terms.
    """

    def __init__(self, c_spec=18, c_c3d=8, c_aero=9):
        super().__init__()
        # 33 raw channels + 3 dynamic spatial operators (gx_b13, gy_b13, lap_b13) = 36 channels
        self.band_att = nn.Sequential(nn.Linear(36, 18), nn.GELU(), nn.Linear(18, 36))
        self.cnn = nn.Sequential(
            nn.Conv2d(36, 20, 3, 2, 1), nn.GELU(),
            nn.Conv2d(20, 28, 3, 2, 1), nn.GELU(),
            nn.Conv2d(28, 32, 3, 2, 1), nn.GELU(),
            nn.Flatten(),
            nn.Linear(32 * 2 * 2, 24), nn.GELU(),
        )
        self.centre = nn.Sequential(nn.Linear(36, 16), nn.GELU())
        # Latent DSD microphysics estimator: predicts [rain_logit, Dm_norm, log10Nw_norm]
        self.dsd_head = nn.Sequential(nn.Linear(40 + c_spec, 32), nn.GELU(), nn.Linear(32, 3))
        # Learnable physical coupling scales (initialized near physical O(1) magnitudes)
        self.phys_scale = nn.Parameter(torch.ones(6) * 0.25)
        self.proj = nn.Sequential(
            nn.Linear(40 + c_spec + c_c3d + c_aero + 9, 48),
            nn.GELU(),
            nn.Dropout(0.15),
        )

    def augment_sat(self, sat):
        b13 = sat[:, 12:13]
        gx = F.pad(0.5 * (b13[:, :, :, 2:] - b13[:, :, :, :-2]), (1, 1, 0, 0))
        gy = F.pad(0.5 * (b13[:, :, 2:, :] - b13[:, :, :-2, :]), (0, 0, 1, 1))
        lap = F.pad(
            b13[:, :, 1:-1, 2:] + b13[:, :, 1:-1, :-2] + b13[:, :, 2:, 1:-1] + b13[:, :, :-2, 1:-1] - 4.0 * b13[:, :, 1:-1, 1:-1],
            (1, 1, 1, 1),
        )
        return torch.cat([sat, gx, gy, lap], 1)

    def encode_sat(self, sat):
        sa = self.augment_sat(sat)
        w = 2.0 * torch.sigmoid(self.band_att(sa.mean((2, 3))))
        sa = sa * w[:, :, None, None]
        z_cnn = self.cnn(sa)
        z_ctr = self.centre(sa[:, :, 7:9, 7:9].mean((2, 3)))
        return torch.cat([z_cnn, z_ctr], 1)  # [B, 40]

    def forward(self, sat, has_sat, spec_phys, c3d, aero, t_td_diff, cos_sol, mask_sat=False, mask_aero=False, mask_dsd=False):
        B = len(spec_phys)
        z_sat = torch.zeros(B, 40, device=spec_phys.device, dtype=spec_phys.dtype)
        if not mask_sat and has_sat.any():
            idx = torch.nonzero(has_sat, as_tuple=True)[0]
            z_sat = z_sat.index_copy(0, idx, self.encode_sat(sat[idx]))
        if mask_sat:
            spec_phys = spec_phys * 0.0
            c3d = c3d * 0.0
        if mask_aero:
            aero = aero * 0.0

        dsd_pred = self.dsd_head(torch.cat([z_sat, spec_phys], 1))
        if mask_dsd:
            p_rain = torch.zeros_like(dsd_pred[:, 0:1])
            dm = torch.zeros_like(dsd_pred[:, 1:2])
            nw = torch.zeros_like(dsd_pred[:, 2:3])
        else:
            p_rain = torch.sigmoid(dsd_pred[:, 0:1])
            dm = dsd_pred[:, 1:2]
            nw = dsd_pred[:, 2:3]

        # Explicit Microphysical-Radiative-Aerosol Closure Terms:
        # aero: [0..2]=t0 (AOD, dust, PM2.5), [3..5]=lead, [6..8]=tendency
        aod_tot = aero[:, 3:4]
        aod_dust = aero[:, 4:5]
        pm25 = aero[:, 5:6]
        p_cld = torch.clamp(c3d[:, 3:4] * 5.0, 0.0, 1.0)
        h_top = c3d[:, 0:1]
        dh_top = c3d[:, 4:5]
        wv_overshoot = spec_phys[:, 8:9]  # B8 - B13
        eye_score = spec_phys[:, 15:16]

        sc = F.softplus(self.phys_scale)
        # 1. Aerosol shortwave dimming
        phi_sw = -sc[0] * aod_tot * (1.0 - 0.65 * p_cld) * F.relu(cos_sol)
        # 2. Twomey / Albrecht CCN drop concentration modulation
        phi_ccn = sc[1] * pm25 * p_cld * nw
        # 3. Evaporative downdraft cooling (stronger for small Dm & high dewpoint depression T-Td)
        phi_evap = -sc[2] * p_rain * F.relu(t_td_diff) * torch.exp(-torch.clamp(dm, -2.0, 2.0))
        # 4. Latent heat release / convective overshoot
        phi_lat = sc[3] * p_rain * (1.0 + F.relu(wv_overshoot))
        # 5. Longwave cloud-top trapping / radiative cooling
        phi_lw = sc[4] * (p_cld * h_top - spec_phys[:, 0:1])
        # 6. Dust radiative heating & 3D cloud deepening
        phi_dust = sc[5] * aod_dust * cos_sol

        phys_flux = torch.cat([
            phi_sw, phi_ccn, phi_evap, phi_lat, phi_lw, phi_dust,
            p_rain, dm * p_rain, nw * p_rain,
        ], 1)  # [B, 9]
        # Zero flux cleanly when satellite is masked
        if mask_sat:
            phys_flux = phys_flux * 0.0

        emb = self.proj(torch.cat([z_sat, spec_phys, c3d, aero, phys_flux], 1))
        return emb, dsd_pred, phys_flux


class VortexCrossAtt(nn.Module):
    """Anisotropic flow- & pressure-gradient-aligned cross-attention with learned spatial decay."""

    def __init__(self, d, heads=4):
        super().__init__()
        self.h = heads
        self.q = nn.Linear(d, d)
        self.kv = nn.Linear(d, 2 * d)
        self.o = nn.Linear(d, d)
        self.decay = nn.Parameter(torch.linspace(0.25, 2.2, heads))
        self.n1 = nn.LayerNorm(d)
        self.ff = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, 2 * d), nn.GELU(), nn.Linear(2 * d, d))

    def forward(self, q, tok, dist):
        B, K, d = tok.shape
        h = self.h
        Q = self.q(self.n1(q)).view(B, h, 1, d // h)
        k, v = self.kv(tok).view(B, K, 2, h, d // h).permute(2, 0, 3, 1, 4)
        a = (Q * k).sum(-1) / (d // h) ** 0.5 - F.softplus(self.decay)[None, :, None] * dist[:, None] / 200.0
        o = (torch.softmax(a, -1)[..., None] * v).sum(2).reshape(B, d)
        q = q + self.o(o)
        return q + self.ff(q)


class NRC3DTurbGraph(nn.Module):
    """
    Bounded-rate 3D NRC / Vortex Turbulence Closure Graph Operator.
    Decomposes neighbor transport into:
      1) Flow-aligned advection (along satellite motion vector mot)
      2) Baroclinic radial/azimuthal vortex transport (along pressure gradient p_grad)
      3) Bounded-rate 3D NRC turbulent eddy diffusivity gated by Bulk Richardson stability & 3D cloud depth.
    """

    def __init__(self, nq, ntok, d=64):
        super().__init__()
        self.q_proj = nn.Sequential(nn.Linear(nq, d), nn.GELU(), nn.Linear(d, d))
        self.tok_proj = nn.Sequential(nn.Linear(ntok + 6, d), nn.GELU(), nn.Linear(d, d))
        self.att = nn.ModuleList([VortexCrossAtt(d), VortexCrossAtt(d)])
        # Bounded-rate NRC 3D eddy diffusivity gate lambda_rate in [0, 0.8]
        self.nrc_rate = nn.Sequential(nn.Linear(d + 5, 32), nn.GELU(), nn.Linear(32, 3))

    def forward(self, q_in, tok_raw, dist, mot, p_grad, c3d, t_td, wind, mask_nrc=False):
        B, K, _ = tok_raw.shape
        # Flow alignment along satellite motion
        nrm_m = torch.clamp(torch.hypot(mot[:, 0:1], mot[:, 1:2]), min=1e-4)
        # tok_raw[..., 12] = dlat/2, tok_raw[..., 13] = dlon_cos/2
        dlat = tok_raw[:, :, 12]
        dlon = tok_raw[:, :, 13]
        along_flow = -(dlat * mot[:, 0:1] + dlon * mot[:, 1:2]) / nrm_m
        cross_flow = (dlon * mot[:, 0:1] - dlat * mot[:, 1:2]) / nrm_m

        # Baroclinic radial & azimuthal (cyclonic) alignment along pressure gradient p_grad[:, 1:3]
        gpx, gpy = p_grad[:, 1:2], p_grad[:, 2:3]
        nrm_p = torch.clamp(torch.hypot(gpx, gpy), min=1e-4)
        radial_p = (dlon * gpx + dlat * gpy) / nrm_p
        tangential_p = (dlon * gpy - dlat * gpx) / nrm_p
        if mask_nrc:
            along_flow = along_flow * 0.0
            cross_flow = cross_flow * 0.0
            radial_p = radial_p * 0.0
            tangential_p = tangential_p * 0.0

        tok_aug = torch.cat([
            tok_raw,
            along_flow.unsqueeze(-1),
            torch.abs(cross_flow).unsqueeze(-1),
            radial_p.unsqueeze(-1),
            tangential_p.unsqueeze(-1),
            mot[:, None, :2].expand(B, K, 2),
        ], -1)

        q = self.q_proj(q_in)
        tok = self.tok_proj(tok_aug)
        for layer in self.att:
            q = layer(q, tok, dist)

        # Bulk Richardson stability proxy & 3D NRC bounded rate damping
        ri_proxy = t_td / (wind ** 2 + 0.5)
        shear_proxy = torch.hypot(mot[:, 0:1], mot[:, 1:2]) + torch.abs(wind) * 0.1
        nrc_in = torch.cat([q, ri_proxy, shear_proxy, p_grad[:, 3:5], c3d[:, 0:1]], 1)
        rates = 0.8 * torch.sigmoid(self.nrc_rate(nrc_in))
        if mask_nrc:
            rates = rates * 0.0
        return q, rates  # [B, d], [B, 3]


class EarthDynNet(nn.Module):
    """
    Unified OMNI-4 (EarthDyn-NRC) Dynamical Model supporting BOTH:
      - mode="auto":    ZERO WeatherNext 3 inputs; evolves 5-var state [T2m, Wind10m, Td2m, Precip, Pressure]
      - mode="coupled": Global synoptic lateral boundary + coupled dynamical core + spatial-uncertainty reliability gate
    """

    def __init__(self, nq, ntok, ns, mode="coupled", d=64):
        super().__init__()
        self.mode = mode
        self.spec_micro = Spec3DMicroEncoder()
        self.turb_graph = NRC3DTurbGraph(nq, ntok, d=d)
        self.sfc = nn.Sequential(nn.Linear(ns + 6, 24), nn.GELU())
        # RK2-style two-stage dynamical tendency network
        in_dim = nq + d + 48 + 24 + 3
        self.tend1 = nn.Sequential(
            nn.Linear(in_dim, 144), nn.GELU(), nn.Dropout(0.1),
            nn.Linear(144, 112), nn.GELU(), nn.Dropout(0.1),
        )
        self.tend2 = nn.Sequential(
            nn.Linear(112 + in_dim, 96), nn.GELU(),
            nn.Linear(96, 64), nn.GELU(),
        )
        # Spatial uncertainty reliability gate for unseen extrapolation
        self.rel_gate = nn.Sequential(nn.Linear(9, 24), nn.GELU(), nn.Linear(24, 2))
        # Outputs:
        #   0..4:   T2m 5 quantiles adjustment / tendency
        #   5..6:   T2m assimilation gains on (own_inno, oi_inno)
        #   7:      WN3 spread scale (coupled) or T2m base scale (auto)
        #   8:      Wind10m forecast
        #   9:      Td2m forecast
        #   10:     log1p(Precip) forecast
        #   11:     Rain (>0.1mm/h) logit
        #   12:     Pressure (hPa - 1013.25) forecast
        self.head = nn.Linear(64, 13)
        if mode == "coupled":
            nn.init.zeros_(self.head.weight)
            nn.init.zeros_(self.head.bias)

    def forward(self, b, mask_sat=False, mask_aero=False, mask_dsd=False, mask_nrc=False):
        q_in = b["q"]
        emb_mm, dsd_pred, phys_flux = self.spec_micro(
            b["sat"], b["has_sat"], b["spec_phys"], b["c3d"], b["aero"],
            b["t_td"], b["cos_sol"], mask_sat=mask_sat, mask_aero=mask_aero, mask_dsd=mask_dsd,
        )
        q_turb, nrc_rates = self.turb_graph(
            q_in, b["tok"], b["d"], b["mot"], b["p_grad"], b["c3d"],
            b["t_td"], b["wind0"], mask_nrc=mask_nrc,
        )
        sfc_in = torch.cat([b["static"], b["cos_sol"], b["t_td"], b["wind0"], b["oi_5var"][:, :3]], 1)
        emb_sfc = self.sfc(sfc_in)

        h_in = torch.cat([q_in, q_turb, emb_mm, emb_sfc, nrc_rates], 1)
        h1 = self.tend1(h_in)
        h2 = self.tend2(torch.cat([h1, h_in], 1))
        o = self.head(h2)

        # Spatial reliability gate gamma in (0, 1): modulates local spatial extrapolation when flag=0
        gate_in = torch.cat([
            b["flag"], b["oi_var"], b["inno_var"], b["lead_oh"],
            torch.clamp(torch.hypot(b["mot"][:, 0:1], b["mot"][:, 1:2]), 0.0, 2.0),
        ], 1)
        gamma = torch.sigmoid(self.rel_gate(gate_in))  # [B, 2]
        eff_oi_gate = torch.where(b["flag"] > 0.5, torch.ones_like(gamma[:, 0:1]), gamma[:, 0:1])
        eff_res_gate = torch.where(b["flag"] > 0.5, torch.ones_like(gamma[:, 1:2]), 0.35 + 0.65 * gamma[:, 1:2])

        if self.mode == "coupled":
            wn = b["wn"]
            p50 = wn[:, 2:3]
            gain = o[:, 5:6] * b["inno"] + o[:, 6:7] * b["inno_oi"] * eff_oi_gate
            spread = (wn - p50) * torch.exp(o[:, 7:8].clamp(-1.3, 1.3))
            t2m_q = (p50 + gain + eff_res_gate * o[:, 0:5] + spread).sort(1).values
            wind_pred = F.relu(b["wn_wind"] + 2.0 * o[:, 8:9])
            td_pred = b["oi_5var"][:, 1:2] + 5.0 * o[:, 9:10]
            rain_log = F.relu(0.3 * b["oi_5var"][:, 3:4] + o[:, 10:11])
            rain_logit = o[:, 11:12]
            pres_pred = 1013.25 + b["p_grad"][:, 0:1] + 5.0 * o[:, 12:13]
        else:
            # Pure Autonomous Mode: ZERO WeatherNext 3 inputs!
            t0_base = torch.where(b["flag"] > 0.5, b["obs_t0_T"], b["oi_5var"][:, 0:1])
            yest_base = torch.where((b["flag"] > 0.5) & (b["has_yest_T"] > 0.5), b["yest_T"], b["oi_yest_T"])
            alpha = torch.sigmoid(o[:, 5:6])
            t_anchor = alpha * t0_base + (1.0 - alpha) * yest_base
            t2m_q = (t_anchor + 4.0 * o[:, 0:5]).sort(1).values
            w0_base = torch.where(b["flag"] > 0.5, b["obs_t0_W"], b["oi_5var"][:, 2:3])
            wind_pred = F.relu(w0_base + 3.0 * o[:, 8:9])
            td_pred = b["oi_5var"][:, 1:2] + 5.0 * o[:, 9:10]
            rain_log = F.relu(0.5 * b["oi_5var"][:, 3:4] + o[:, 10:11])
            rain_logit = o[:, 11:12]
            pres_pred = 1013.25 + b["p_grad"][:, 0:1] + 5.0 * o[:, 12:13]

        return {
            "t2m_q": t2m_q,
            "wind": wind_pred[:, 0],
            "td": td_pred[:, 0],
            "rain_log": rain_log[:, 0],
            "rain_logit": rain_logit[:, 0],
            "pres": pres_pred[:, 0],
            "dsd_pred": dsd_pred,
            "phys_flux": phys_flux,
        }
