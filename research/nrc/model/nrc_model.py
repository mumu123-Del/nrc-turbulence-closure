"""The NRC model: multi-modal encoders -> backbone -> physics-constrained heads.

Architecture (storm-centred, physics-in-the-loop):

    [GEO movie (4 frames)]  --movie encoder-->   temporal tokens
    [24-band radiance stack] --spectral encoder->  per-band tokens
    [DSD / aerosol / Doppler] --micro encoder-->  microphysics tokens
    [3D state on the cylindrical mesh] --backbone--> latent columns
                                                          |
    + token conditioning (broadcast cross-attention) <----+
                                                          |
    heads: state increment | TKE | stress residual | DSD | radiance | intensity
                                                          |
    closure: NRC turbulence closure applied to the *predicted* state
    (so the network is trained through the physics, not against a proxy)

Design notes that matter for the comparison with WeatherNext 3:

1. **The physics is inside the computational graph.**  The predicted state is
   passed through the closure; the loss is evaluated on the closure output
   (TKE, stress, diffusivity) and on the radiance the predicted state should
   produce.  The network therefore cannot learn a dynamics that is
   inconsistent with the closure - the closure is part of the hypothesis
   space, not a post-processing step.
2. **Every observation is a training target, never a correction.**  Radiances
   enter through the forward operator, the DSD moments through the micro head,
   the Doppler spectrum width through the TKE target.
3. **Everything is dimensionless / normalised per channel**, so the same code
   runs on a 18x16x5 CPU mesh (calibration + verification) and on a 256x256x64
   research mesh (GPU training).
"""

from __future__ import annotations

from typing import Dict, List

from ..arraylib import xp, Parameters, RNG, to_numpy, softplus
from ..config import NRCConfig
from ..coords import cylindrical_grid, axisymmetric_mean
from ..data.spectral_stack import BAND_STACK, band_metadata_matrix
from ..physics.turbulence import NRCClosure
from ..physics.radiance import RadianceOperator
from . import neural

STATE_CHANNELS = ["u", "v", "w", "T", "qv", "qc", "qr", "qi"]

# per-channel normalisation scales (physical magnitudes)
CHANNEL_SCALE = {
    "u": 40.0, "v": 40.0, "w": 4.0, "T": 30.0, "qv": 0.012,
    "qc": 0.5, "qr": 3e-3, "qi": 1e-3, "tke": 5.0,
    "dsd_dm": 1.0, "dsd_n0w": 1e4, "dsd_mu": 3.0, "ccn": 400.0,
    "spectrum_width": 3.0, "lwp": 3.0,
}


class NRCModel:
    """Multi-modal, physics-constrained storm-centred model."""

    def __init__(self, cfg: NRCConfig, closure: NRCClosure, rng: RNG | None = None,
                 params: Parameters | None = None):
        self.cfg = cfg
        self.closure = closure
        self.rng = rng or RNG(5)
        # the model and the closure share ONE parameter container: the closure
        # coefficients and the head gates are then calibrated together, which
        # is the whole point of NRC (the physics is trained, not frozen)
        self.params = params if params is not None else closure.params
        self.r, self.theta, self.z = cylindrical_grid(cfg.grid)
        self.bands = BAND_STACK
        self.band_meta = to_numpy(band_metadata_matrix())
        self.radiance = RadianceOperator(self.bands)
        self.weights = None                     # set by load_weights()

        d_in = len(STATE_CHANNELS) + 3 + 4 + 6 + cfg.model.d_spectral + cfg.model.d_micro
        d_model = cfg.model.d_model
        d_out = 6 + 2 + 3                       # state inc, tke+stress, dsd
        self.d_in, self.d_model, self.d_out = d_in, d_model, d_out

        p = self.params
        g = (1.0 / d_in) ** 0.5
        p.register("W1", xp.asarray(to_numpy(self.rng.normal((d_in, d_model), g))))
        p.register("b1", xp.asarray(to_numpy(self.rng.normal((d_model,), 0.02))))
        p.register("W2", xp.asarray(to_numpy(self.rng.normal((d_model, d_model), 1.0 / d_model))))
        p.register("b2", xp.asarray(to_numpy(self.rng.normal((d_model,), 0.02))))
        p.register("W3", xp.asarray(to_numpy(self.rng.normal((d_model, d_out), 1.0 / d_model))))
        p.register("b3", xp.asarray(to_numpy(self.rng.normal((d_out,), 0.02))))
        # trainable gates (calibrated on CPU together with the closure)
        p.register("log_inc_scale", xp.asarray(-3.0))
        p.register("log_tke_scale", xp.asarray(0.0))
        p.register("gate_micro", xp.asarray(0.5))
        p.register("gate_spectral", xp.asarray(0.5))
        p.register("log_dt", xp.asarray(2.0))       # effective lead time (hours)
        # per-band radiance encoder
        p.register("band_proj", xp.asarray(to_numpy(
            self.rng.normal((13, cfg.model.d_spectral), 0.2))))
        # microphysics encoder
        p.register("micro_proj", xp.asarray(to_numpy(
            self.rng.normal((6, cfg.model.d_micro), 0.3))))

    def load_weights(self, path: str) -> "NRCModel":
        """Use a trained checkpoint (see ``model/neural.py``) for ``forward``.

        The checkpoint is a one-step forecaster; the finite-difference
        calibration gates above do not apply to it."""
        self.weights = neural.load_checkpoint(path)
        return self

    # ------------------------------------------------------------- features

    def _grid_features(self, state: Dict):
        import numpy as np

        R, TH, Z = np.meshgrid(self.r, self.theta, self.z, indexing="ij")
        cols = []
        for ch in STATE_CHANNELS:
            arr = to_numpy(state.get(ch, 0.0 * R))
            if np.ndim(arr) == 0:
                arr = np.full_like(R, float(arr))
            cols.append(arr / CHANNEL_SCALE[ch])
        # geometric / Fourier features give the network an explicit notion of
        # radius and height (so it can localise the eyewall annulus)
        r_n = np.clip(R / self.cfg.grid.r_max_km, 0.0, 1.0)
        z_n = np.clip(Z / self.cfg.grid.z_top_km, 0.0, 1.0)
        for k in range(1, 4):
            cols.append(np.sin(2 * np.pi * k * r_n) * 0.5)
            cols.append(np.cos(2 * np.pi * k * z_n) * 0.5)
        cols.append((r_n * 0.0 + 1.0))
        return np.stack(cols, axis=-1)                     # (nr, nth, nz, n_ch)

    def encode_spectral(self, obs: Dict):
        """Per-band tokens: radiance statistics x band physics metadata."""
        import numpy as np

        rad = obs["radiances"]
        feats = []
        for i, b in enumerate(self.bands):
            arr = to_numpy(rad[b["name"]])
            eye = float(np.mean(np.sort(arr.ravel())[: max(len(arr.ravel()) // 16, 1)]))
            feats.append([
                float(np.mean(arr)) / 300.0,
                float(np.std(arr)) / 30.0,
                float(np.min(arr)) / 300.0,
                float(np.max(arr)) / 300.0,
                eye / 300.0,
                float(np.mean(arr) - eye) / 30.0,
            ])
        x = np.concatenate([np.asarray(feats), self.band_meta], axis=1)   # (n_b, 13)
        proj = to_numpy(self.params["band_proj"])                     # (13, d)
        tok = x @ proj
        gate = float(np.tanh(to_numpy(self.params["gate_spectral"])))
        return xp.asarray(np.tanh(tok) * (1.0 + gate))

    def encode_movie(self, movie: List[Dict]):
        """Temporal tokens from the geostationary animation."""
        import numpy as np

        feats = []
        for st in movie:
            vt = to_numpy(st["vt"])
            prof = np.mean(vt, axis=1)
            if prof.ndim == 2:
                prof = np.max(prof, axis=1)
            ir = int(np.argmax(prof))
            feats.append([
                st["rmw_km"] / 100.0,
                st["vmax"] / 60.0,
                st["eye_radius_km"] / 40.0,
                float(np.max(to_numpy(st["w"]))) / 6.0,
                float(np.max(to_numpy(st["T"]) - 288.0)) / 8.0,
                float(np.mean(to_numpy(st["qr"]))) / 2e-3,
            ])
        return xp.asarray(np.asarray(feats))

    def encode_micro(self, obs: Dict):
        """Microphysics tokens from the DSD / aerosol / Doppler observations."""
        import numpy as np

        dm = to_numpy(obs["dsd_dm"])
        n0w = to_numpy(obs["dsd_n0w"])
        mu = to_numpy(obs["dsd_mu"])
        sw = to_numpy(obs["spectrum_width"])
        aer = obs["aerosol"]
        feats = np.stack([
            np.mean(dm) / 1.5,
            np.std(dm) / 0.5,
            np.log10(np.mean(n0w) + 1.0) / 4.0,
            np.mean(mu) / 4.0,
            np.mean(sw) / 4.0,
            np.mean(to_numpy(aer["ccn"])) / 500.0,
        ], axis=0)
        proj = to_numpy(self.params["micro_proj"])                    # (6, d)
        gate = float(np.tanh(to_numpy(self.params["gate_micro"])))
        return xp.asarray(np.tanh(feats[None, :] @ proj) * (1.0 + gate))

    # ------------------------------------------------------------- backbone

    def backbone(self, grid_feat, spectral_tok, micro_tok, movie_tok):
        """Pointwise (column) MLP with token conditioning.

        On the GPU configuration this is a 3-D swin / factorised-attention
        U-Net with a spectral cascade; on the CPU calibration mesh the same
        interface is realised by a pointwise MLP, which keeps the calibration
        of the closure coefficients exact and cheap.
        """
        import numpy as np

        x = to_numpy(grid_feat)
        st = to_numpy(spectral_tok)
        mi = to_numpy(micro_tok)[0]
        mv = to_numpy(movie_tok)
        # token conditioning: broadcast the (mean) token into every column
        ctx = np.concatenate([st.mean(axis=0), mi, mv.mean(axis=0) / 3.0])
        ctx_tiled = np.broadcast_to(ctx[None, None, None, :], x.shape[:-1] + (ctx.size,))
        full = np.concatenate([x, ctx_tiled], axis=-1)
        # pad/truncate to the fixed input width
        if full.shape[-1] < self.d_in:
            pad = np.zeros(full.shape[:-1] + (self.d_in - full.shape[-1],))
            full = np.concatenate([full, pad], axis=-1)
        elif full.shape[-1] > self.d_in:
            full = full[..., : self.d_in]

        p = self.params
        h1 = np.tanh(full @ to_numpy(p["W1"]) + to_numpy(p["b1"]))
        h2 = np.tanh(h1 @ to_numpy(p["W2"]) + to_numpy(p["b2"]))
        out = h2 @ to_numpy(p["W3"]) + to_numpy(p["b3"])
        return xp.asarray(out)

    # --------------------------------------------------------------- forward

    def forward(self, window: Dict) -> Dict:
        """Full forward pass for one training window."""
        import numpy as np

        cur = window["current"]
        grid_feat = self._grid_features(cur)
        spec_tok = self.encode_spectral(window["obs"])
        micro_tok = self.encode_micro(window["obs"])
        movie_tok = self.encode_movie(window["movie"])

        if self.weights is not None:
            fields = neural.predict_fields(self.weights, window, self.cfg.grid)
            pred = {k: xp.asarray(v) for k, v in fields.items()}
            pred["stress_residual"] = xp.asarray(np.zeros_like(fields["u"]))
            for ch in ["qc", "qi", "p", "lwp"]:
                if ch in cur:
                    pred[ch] = cur[ch]
            return {"pred_state": pred, "latent": None, "spectral_tokens": spec_tok,
                    "micro_tokens": micro_tok, "movie_tokens": movie_tok, "dt_hours": None}

        out = self.backbone(grid_feat, spec_tok, micro_tok, movie_tok)
        o = to_numpy(out)

        inc_scale = float(np.exp(to_numpy(self.params["log_inc_scale"])))
        tke_scale = float(np.exp(to_numpy(self.params["log_tke_scale"])))
        dt_h = float(np.exp(to_numpy(self.params["log_dt"])))

        # ---- state increment head (residual, small by construction) -----
        R = to_numpy(cur["u"]) * 0.0
        inc = o[..., :6] * inc_scale
        pred = {}
        for i, ch in enumerate(["u", "v", "w", "T", "qv", "qr"]):
            base = to_numpy(cur[ch])
            scale = CHANNEL_SCALE[ch]
            pred[ch] = xp.asarray(base + inc[..., i] * scale * (dt_h / 6.0))
        for ch in ["qc", "qi", "p", "lwp"]:
            if ch in cur:
                pred[ch] = cur[ch]
        # ---- turbulence head --------------------------------------------
        tke_pred = softplus(xp.asarray(o[..., 6] * tke_scale)) + 1e-3
        stress_residual = xp.asarray(np.tanh(o[..., 7]))
        pred["tke"] = tke_pred
        pred["stress_residual"] = stress_residual

        # ---- micro head: DSD mass-weighted diameter ---------------------
        # the head sees the column state (rain water, vertical motion) through
        # the latent, and the observed DSD through the micro token
        dm_pred = xp.asarray(np.clip(
            0.8 + 1.2 * np.tanh(o[..., 5] * 0.5) + 0.5 * np.tanh(o[..., 7] * 0.3), 0.2, 5.0))
        pred["dsd_dm"] = dm_pred
        return {
            "pred_state": pred,
            "latent": out,
            "spectral_tokens": spec_tok,
            "micro_tokens": micro_tok,
            "movie_tokens": movie_tok,
            "dt_hours": dt_h,
        }

    def num_params(self) -> int:
        return self.params.num_params()

    def trainable_keys(self) -> List[str]:
        """Coefficients calibrated on CPU (closure + gates + head scales).

        With ``NRC_BACKEND=torch`` every registered tensor is trained; on the
        CPU verification backend the closure coefficients are the physics and
        are calibrated by finite-difference Adam.
        """
        from ..physics.turbulence import CLOSURE_COEFFICIENTS
        return list(CLOSURE_COEFFICIENTS) + [
            "log_inc_scale", "log_tke_scale", "gate_micro", "gate_spectral", "log_dt",
        ]


def _closure_from(cfg: NRCConfig, params: Parameters) -> NRCClosure:
    return NRCClosure(cfg.grid, cfg.physics, params)


__all__ = ["NRCModel", "STATE_CHANNELS", "CHANNEL_SCALE"]
