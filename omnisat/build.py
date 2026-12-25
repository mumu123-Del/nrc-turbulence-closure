"""Assemble one array file from obs, WN3, satellite patches, aerosol and static descriptors.   python build.py

Also runs last round's geometry-supervised 3D cloud network (satfusion/learn, frozen weights) on every patch.
"""
import os
import sys

import numpy as np
import torch

from common import DATA, LEADS, epoch, inits, stations

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "satfusion"))
from learn.model import Net as CloudNet  # noqa: E402

ST = stations()
S = len(ST)
US = [i for i, s in enumerate(ST) if s["region"] == "us"]
AS = [i for i, s in enumerate(ST) if s["region"] == "asia"]
LAT, LON = np.array([s["lat"] for s in ST]), np.array([s["lon"] for s in ST])


def cos_zenith():
    sub = np.array([140.7 if s["region"] == "asia" else -75.2 for s in ST])
    cg = np.cos(np.radians(LAT)) * np.cos(np.radians(LON - sub))
    return np.cos(np.arccos(cg) + np.arctan2(6378 * np.sqrt(1 - cg**2), 42164 - 6378 * cg))


def load_sat(t):
    """[S,16,32,32] physical units (reflectance 0-1, brightness temperature K), NaN where unavailable."""
    out = np.full((S, 16, 32, 32), np.nan, np.float32)
    k = np.array([10000] * 6 + [50] * 10, np.float32)[None, :, None, None]
    for region, idx in (("us", US), ("asia", AS)):
        p = f"{DATA}/sat/{region}_{t}.npy"
        if os.path.exists(p):
            a = np.load(p)
            out[idx] = np.where(a == -32768, np.nan, a / k)
    return out


def cloud3d(nets, x, cz):
    """Cloud-top height (median, km) at the station, patch mean and spread, and cloud probability."""
    bands = [7, 9, 10, 12, 14, 15]  # ABI/AHI 8, 10, 11, 13, 15, 16
    bt = np.where(np.isfinite(x[:, bands]), x[:, bands], 290.0)
    b13 = bt[:, 3]
    ch = [(b13 - 260) / 30] + [(bt[:, i] - b13) / 10 for i in (0, 1, 2, 4, 5)]
    ch += [np.broadcast_to(cz[:, None, None], b13.shape), np.broadcast_to(LAT[:, None, None] / 45, b13.shape)]
    f = torch.from_numpy(np.stack(ch, 1).astype(np.float32))
    with torch.no_grad():
        h, p = 0, 0
        for n in nets:
            q, logit = n(f)
            h, p = h + q[:, 1] / len(nets), p + torch.sigmoid(logit) / len(nets)
    hc = h * (p > 0.5)
    out = np.stack([hc[:, 14:18, 14:18].mean((1, 2)), hc.mean((1, 2)), hc.std((1, 2)), p.mean((1, 2))], 1)
    out[~np.isfinite(x[:, 12]).all((1, 2))] = np.nan
    return out.astype(np.float32)


def main():
    torch.set_num_threads(4)
    nets = []
    for k in range(3):
        n = CloudNet("M")
        n.load_state_dict(torch.load(f"{os.path.dirname(__file__)}/../satfusion/learn/weights/M_{k}.pt"))
        nets.append(n.eval())
    cz = cos_zenith()
    aero = np.load(f"{DATA}/aero.npz")
    meta, rows = [], {k: [] for k in ("wn", "prev", "wind", "cloud", "sat", "c3d", "aero")}
    for split in ("train", "val", "test"):
        for t in inits(split):
            e = epoch(t)
            p = f"{DATA}/wn3/{split}_{e}.npz"
            if not os.path.exists(p):
                print("no WN3 for", split, t)
                continue
            w = np.load(p)
            now, before = load_sat(e), load_sat(e - 3600)
            small = np.stack([a.reshape(S, 16, 16, 2, 16, 2).mean((3, 5)) for a in (now, before)], 1)
            meta.append((split, e))
            rows["wn"].append(w["t"])
            rows["prev"].append(w["t_prev"])
            rows["wind"].append(w["wind"])
            rows["cloud"].append(w["cloud"])
            rows["sat"].append(small.astype(np.float16))
            rows["c3d"].append(np.stack([cloud3d(nets, now, cz), cloud3d(nets, before, cz)], 1))
            rows["aero"].append(aero[str(e)])
    out = {k: np.stack(v) for k, v in rows.items()}
    np.savez(f"{DATA}/ds.npz", split=np.array([m[0] for m in meta]), init=np.array([m[1] for m in meta]),
             static=np.load(f"{DATA}/static.npy"), cz=cz, **out)
    print("built", len(meta), {s: sum(m[0] == s for m in meta) for s in ("train", "val", "test")},
          "sat missing fraction", round(float(np.isnan(out["sat"][:, :, 0, 12]).mean()), 3))


if __name__ == "__main__":
    main()
