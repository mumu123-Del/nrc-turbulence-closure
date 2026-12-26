"""Independent audit probes for research/nrc. Run from repo root: python3 review/probe.py"""
import copy, json, sys
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "research"))
import numpy as np
from nrc.config import get_config
from nrc.data.synthetic import build_dataset
from nrc.model.nrc_model import NRCModel
from nrc.model.losses import nrc_loss, STATE_KEYS
from nrc.physics.turbulence import NRCClosure
from nrc.arraylib import Parameters, finite_difference_gradient as fdg
from nrc.train.train import Adam, calibration_loss
from nrc.coords import azimuthal_power

cfg = get_config("calibrate")
ds = build_dataset(cfg, n_windows=2, seed=3)
W = cfg.train.loss_weights

def make():
    c = NRCClosure(cfg.grid, cfg.physics, Parameters())
    return NRCModel(cfg, c, params=c.params), c

def losses(m, c, persist=False):
    total = spec = 0.0
    for win in ds:
        out = m.forward(win)
        if persist:
            pred = dict(out["pred_state"], **{k: win["current"][k] for k in STATE_KEYS})
            out = dict(out, pred_state=pred)
        t, terms = nrc_loss(m, c, win, out)
        total += t / len(ds)
        spec += W["spectral"] * terms["spectral"] / len(ds)
    return {"total": total, "spectral": spec, "other": total - spec}

def rmse(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))

m, c = make()
res = {"n_params": m.num_params(), "n_trainable": len(m.trainable_keys()),
       "init": losses(m, c), "persistence": losses(m, c, True)}
g = fdg(lambda: calibration_loss(m, c, ds), c.params, m.trainable_keys(), eps=1e-3)
res["zero_gradient"] = [k for k, v in g.items() if float(np.ravel(v)[0]) == 0.0]

win = ds[0]
out = m.forward(win)
base = out["pred_state"]
x = copy.deepcopy(win)
x["obs"]["aerosol"]["ccn"] = x["obs"]["aerosol"]["ccn"] * 10
new = m.forward(x)["pred_state"]
res["ccn_x10_max_change"] = max(float(np.abs(new[k] - base[k]).max()) for k in ("u", "T", "tke", "dsd_dm"))
x = dict(win, obs=win["obs_next"])
res["radiance_vs_obs_t"] = nrc_loss(m, c, win, out)[1]["radiance"]
res["radiance_vs_obs_t1"] = nrc_loss(m, c, x, out)[1]["radiance"]
for k, s in (("v", 40), ("qr", 3e-3)):
    p = azimuthal_power(win["next"][k] / s, axis=1)
    res[f"truth_empty_bins_{k}"] = float((p < 1e-20).mean())
k_eq = np.asarray(c.equilibrate_tke(win["current"], rmw_km=win["current"]["rmw_km"]).tke)
res["equil_at_floor"] = float((k_eq <= 2e-4).mean())
res["equil_at_cap"] = float((k_eq >= 79.9).mean())

opt = Adam(c.params, lr=0.08, betas=cfg.train.betas)
for _ in range(8):
    opt.step(fdg(lambda: calibration_loss(m, c, ds), c.params, m.trainable_keys(), eps=1e-3))
res["trained"] = losses(m, c)
pred = m.forward(ds[1])["pred_state"]
res["rmse_window1"] = {k: {"model": rmse(pred[k], ds[1]["next"][k]),
                           "persistence": rmse(ds[1]["current"][k], ds[1]["next"][k])} for k in STATE_KEYS}
(HERE / "probe_results.json").write_text(json.dumps(res, indent=2) + "\n")
print(json.dumps(res, indent=2))
