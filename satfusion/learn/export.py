"""Web data from the trained models.   python -m learn.export OUTDIR"""
import datetime as dt
import glob
import json
import os
import shutil
import sys

import numpy as np
import torch
from PIL import Image

os.environ.setdefault("SATFUSION_CACHE", "/tmp/sfcache_export")
from learn.cases import *                                        # noqa: E402,F403
from learn.data import native, geometry, pack                    # noqa: E402
from learn.evaluate import lut_fit, lut_apply, models, predict, design, RES   # noqa: E402
from learn.model import load, OUT, B13                           # noqa: E402

FRAMES = [dt.datetime(2026, 12, 18, 3, 0) + dt.timedelta(minutes=20 * i) for i in range(7)]
STEP = 0.15


def png(path, *ch):
    Image.fromarray(np.stack([np.clip(np.nan_to_num(c), 0, 255) for c in ch], -1).round().astype(np.uint8)).save(path, optimize=True)


def east_asia(out, lut, ms, corr):
    lat = np.arange(EASIA[0][1], EASIA[0][0] - 1e-9, -STEP)
    lon = np.arange(EASIA[1][0], EASIA[1][1] + 1e-9, STEP)
    lon, lat = np.meshgrid(lon, lat)
    frames = []
    for n, t in enumerate(FRAMES):
        x, pix = native(t, EASIA)
        la, cz = geometry(pix, x.shape[1:], EASIA)
        s = dict(x=pack(x), lat=la, cz=cz)
        q, pc = predict(ms["M"], s)
        H, W = la.shape

        def at(h):
            r, c = pix(lat, lon, h)
            return np.clip(np.round(r).astype(int), 0, H - 1), np.clip(np.round(c).astype(int), 0, W - 1)

        h = np.zeros(lat.shape)
        for _ in range(3):   # fixed-point parallax correction with the predicted height
            i = at(h)
            h = np.where(pc[i] > 0.5, np.clip(q[1][i], 0, 19), 0)
        i = at(h)
        bt = s["x"][:, i[0], i[1]].astype(np.float32) / 100
        base = lut_apply(lut, bt[B13])
        r = dict(M=q[1][i], bt=bt, lat=la[i].astype(np.float32), cz=cz[i].astype(np.float32))
        flat = {k: (v.reshape(6, -1) if k == "bt" else v.ravel()) for k, v in r.items()}
        polar = (flat["M"] + design(flat, "M") @ corr).reshape(lat.shape)
        png(f"{out}/ea{n}.png", q[1][i] / 20 * 255, pc[i] * 255, (bt[B13] - 180) / 140 * 255)
        png(f"{out}/eb{n}.png", (q[2][i] - q[0][i]) / 10 * 255, base / 20 * 255, polar / 20 * 255)
        frames.append(dict(time=t.strftime("%Y-%m-%dT%H:%MZ"), a=f"ea{n}.png", b=f"eb{n}.png"))
        shutil.rmtree(os.environ["SATFUSION_CACHE"], ignore_errors=True)
        print("frame", t, flush=True)
    json.dump(dict(box=dict(lat=EASIA[0], lon=EASIA[1]), size=[lat.shape[1], lat.shape[0]], step=STEP, frames=frames),
              open(f"{out}/eastasia.json", "w"))


def pacific_maps(out, lut, ms):
    """Held-out tropical scene: stereo geometry vs the single-satellite model vs the look-up table."""
    import matplotlib
    cmap = matplotlib.colormaps["turbo"]
    s = load(f"{OUT}/test/04.npz")
    q, pc = predict(ms["M"], s)
    cloud = s["cm"] == 1
    maps = dict(stereo=s["h"].astype(np.float32), model=np.where(cloud, q[1], np.nan),
                lut=np.where(cloud, lut_apply(lut, s["x"][B13] / 100), np.nan))
    for name, v in maps.items():
        rgb = cmap(np.clip(np.nan_to_num(v) / 17, 0, 1))[..., :3] * 255
        rgb[~np.isfinite(v)] = (12, 20, 36)
        Image.fromarray(rgb[::2, ::2].astype(np.uint8)).save(f"{out}/pac_{name}.png", optimize=True)
    return TEST[4][0].strftime("%Y-%m-%dT%H:%MZ")


def main(out):
    torch.set_num_threads(4)
    lut, ms = lut_fit(), models()
    read = lambda n: json.load(open(f"{RES}/{n}.json"))
    viirs = read("viirs")
    east_asia(out, lut, ms, np.array(viirs["corr"]["M"]))
    t = pacific_maps(out, lut, ms)
    aero = read("aerosol")
    aero["wins_persistence"] = sum(c["learned"] < c["persistence"] for c in aero["cases"])
    viirs.pop("corr")
    json.dump(dict(pacific=read("pacific"), viirs=viirs, evolve=read("evolve"), aerosol=aero, pacificMapTime=t),
              open(f"{out}/learn.json", "w"))
    shutil.copy(f"{RES}/aerosol_maps.json", f"{out}/aerosol_maps.json")


if __name__ == "__main__":
    main(sys.argv[1])
