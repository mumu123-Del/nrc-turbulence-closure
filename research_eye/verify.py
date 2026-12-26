"""Inference-only check from a fresh clone: unpack the data snapshot, rerun the test evaluation with the committed
weights, compare with the committed numbers, and recompute intensity MAE from committed predictions.
usage: EYE_DATA=/tmp/eye_verify/packed python verify.py      (needs numpy, torch CPU; ~2 minutes, ~1.5 GB disk)"""
import glob, io, json, os, sys, tarfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault("EYE_DATA", "/tmp/eye_verify/packed")
import common
import eval3d

root = os.path.dirname(common.D)
buf = io.BytesIO(b"".join(open(p, "rb").read() for p in sorted(glob.glob(f"{HERE}/data/eye_samples.tar.part*"))))
with tarfile.open(fileobj=buf) as t:
    t.extractall(root, filter="data")
del buf
common.consolidate(f"{root}/s", common.D)
D = common.Data()
g = np.load(f"{HERE}/data/gprof_rain.npz")
mm = np.load(f"{common.D}/gprof.npy", mmap_mode="r+")
mm[:] = 0
where = {n: i for i, n in enumerate(D.name)}
mm[[where[n] for n in g["name"]]] = g["g"]
mm.flush()
del D, mm

committed = json.load(open(f"{HERE}/results/results_3d.json"))
keep = {p: open(f"{HERE}/results/{p}", "rb").read() for p in ("results_3d.json", "examples.npz")}
eval3d.main()
fresh = json.load(open(f"{HERE}/results/results_3d.json"))
for p, b in keep.items():
    open(f"{HERE}/results/{p}", "wb").write(b)
worst = 0.0
for k in ("mse_full", "mse_common", "eyewall_profile_mae_gm3"):
    for m, v in committed[k].items():
        worst = max(worst, abs(fresh[k][m] - v))
print("3-D reconstruction: max |fresh - committed| =", worst)
P = np.load(f"{HERE}/results/intensity_test_predictions.npz")
I = json.load(open(f"{HERE}/results/results_intensity.json"))
d = max(abs(float(np.abs(P[k] - P["y"]).mean()) - v) for k, v in I["mae_kt"].items())
print("intensity: max |MAE(recomputed) - committed| =", d)
sys.exit(0 if worst < 1e-4 and d < 1e-4 else 1)
