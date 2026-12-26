"""Independent checks of the NRC v0.1 framework (main @ 98e8488).

Usage, from the repository root:  python3 review/probe.py   (needs numpy, scipy)
Read-only: nothing in the repository is modified.
"""
import inspect
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "research"))

import nrc.train.train as T
from nrc.arraylib import Parameters, RNG, to_numpy
from nrc.config import get_config
from nrc.coords import azimuthal_power
from nrc.data.synthetic import build_dataset
from nrc.model.losses import nrc_loss
from nrc.model.nrc_model import NRCModel
from nrc.physics.radiance import adjoint_test
from nrc.physics.turbulence import NRCClosure

cfg = get_config("calibrate")
ds = build_dataset(cfg, n_windows=4, seed=3)   # windows 0,1 train; 2,3 held out
trained = {}


class Capture(NRCModel):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        trained["m"] = self


def evaluate(model):
    agg = {}
    for w in ds[2:]:
        out = model.forward(w)
        _, terms = nrc_loss(model, model.closure, w, out)
        for k, v in terms.items():
            if isinstance(v, float):
                agg[k] = agg.get(k, 0) + v / 2
    agg["TOTAL"] = sum(cfg.train.loss_weights.get(k, 0) * v for k, v in agg.items())
    agg["TOTAL_without_spectral"] = agg["TOTAL"] - cfg.train.loss_weights["spectral"] * agg["spectral"]
    return agg


closure = NRCClosure(cfg.grid, cfg.physics, Parameters())
before_model = NRCModel(cfg, closure, rng=RNG(5), params=closure.params)

print("## 1. held-out loss, before -> after calibration (8 steps)")
T.NRCModel = Capture
res = T.train_calibration(cfg, ds[:2], steps=8, lr=0.08, log_every=8)
a, b = evaluate(before_model), evaluate(trained["m"])
print(f"train total {res['loss_initial']:.3f} -> {res['loss_final']:.3f}")
for k in a:
    print(f"  {k:24s} {a[k]:.6g} -> {b[k]:.6g}")

print("## 2. forecast RMSE on held-out windows vs persistence")
for k in ("u", "v", "w", "T", "qv", "qr"):
    err = lambda get: np.mean([np.sqrt(np.mean((to_numpy(get(w)) - to_numpy(w["next"][k])) ** 2)) for w in ds[2:]])
    m = err(lambda w: trained["m"].forward(w)["pred_state"][k])
    p = err(lambda w: w["current"][k])
    print(f"  {k:3s} model {m:.6g}  persistence {p:.6g}")

print("## 3. CCN x10: max change in outputs")
w = ds[2]
base = before_model.forward(w)["pred_state"]
aer = dict(w["obs"]["aerosol"], ccn=to_numpy(w["obs"]["aerosol"]["ccn"]) * 10)
pert = before_model.forward(dict(w, obs=dict(w["obs"], aerosol=aer)))["pred_state"]
for k in ("v", "T", "dsd_dm"):
    print(f"  {k}: {np.max(np.abs(to_numpy(pert[k]) - to_numpy(base[k])))}")

print("## 4. azimuthal power of target qr: fraction of wavenumbers below 1e-20")
pw = to_numpy(azimuthal_power(to_numpy(ds[2]["next"]["qr"]) / 3e-3, axis=1))
print("  ", np.mean(pw < 1e-20))

print("## 5. adjoint_test source")
print(inspect.getsource(adjoint_test))

print("## 6. TKE ceiling in verify.py's storm")
path = Path(__file__).resolve().parents[1] / "research/scripts/verify.py"
head = path.read_text().split("    n2 = to_numpy(moist_brunt")[0]
ns = {"__file__": str(path), "__name__": "verify_head"}
exec(head.replace("def main() -> Dict:", "def main():") + "    return cl, state, rmw\n", ns)
cl, state, rmw = ns["main"]()
k = to_numpy(cl.equilibrate_tke(state, rmw_km=rmw).tke)
print(f"  max {k.max()}  cells at 80.0: {int(np.sum(np.isclose(k, 80)))} of {k.size}")
