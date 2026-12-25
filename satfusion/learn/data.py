"""Build training/test scenes.   python -m learn.data SPLIT [SHARD NSHARD]

Inputs are Himawari-9 native 2 km pixels.  Labels are H9×GOES-18 stereo heights splatted onto the
Himawari pixel that actually sees each cloud top (parallax is handled by the geometry itself).
"""
import datetime as dt
import os
import shutil
import sys

import numpy as np

OUT = os.environ.get("SF_DATA", "/tmp/sfdata")
SHARD = int(sys.argv[2]) if len(sys.argv) > 2 else 0
os.environ["SATFUSION_CACHE"] = f"/tmp/sfcache{SHARD}"
from satfusion_pipeline import geo                     # noqa: E402
from satfusion_pipeline.stereo import grid, stereo, PARAMS  # noqa: E402
from learn.cases import *                              # noqa: E402,F403

BANDS = (8, 10, 11, 13, 15, 16)


def native(t, box, bands=BANDS):
    """Six brightness temperatures on the Himawari 2 km grid covering box, and the projection."""
    disks = [geo.himawari(t, b, *box) for b in bands]
    d = disks[bands.index(13)]
    la, lo = np.meshgrid(np.linspace(*box[0], 60), np.linspace(*box[1], 60))
    r, c = d._pix(*geo.view_angles(la, lo, 0.0, d.sub_lon))
    r0, r1 = max(0, int(r.min())), min(d.data.shape[0], int(r.max()) + 1)
    c0, c1 = max(0, int(c.min())), min(d.data.shape[1], int(c.max()) + 1)
    x = np.stack([k.data[r0:r1, c0:c1] for k in disks])

    def pix(lat, lon, h):
        rr, cc = d._pix(*geo.view_angles(lat, lon, h, d.sub_lon))
        return rr - r0, cc - c0

    return x, pix


def geometry(pix, shape, box):
    """Latitude and satellite zenith angle of every native pixel (inverted from a coarse forward map)."""
    from scipy.interpolate import griddata
    la, lo = np.meshgrid(np.arange(box[0][0] - 3, box[0][1] + 3.1, 1.0), np.arange(box[1][0] - 4, box[1][1] + 4.1, 1.0))
    r, c = pix(la, lo, 0.0)
    lam = np.radians(lo - 140.7)
    cosg = np.cos(np.radians(la)) * np.cos(lam)
    zen = np.arccos(cosg) + np.arctan2(6378 * np.sqrt(1 - cosg**2), 42164 - 6378 * cosg)
    rr, cc = np.mgrid[0:shape[0]:16, 0:shape[1]:16]
    from scipy.ndimage import zoom
    out = []
    for v in (la, np.cos(zen)):
        g = griddata((r.ravel(), c.ravel()), v.ravel(), (rr, cc), method="linear")
        g = np.where(np.isfinite(g), g, griddata((r.ravel(), c.ravel()), v.ravel(), (rr, cc), method="nearest"))
        out.append(zoom(g, (shape[0] / g.shape[0], shape[1] / g.shape[1]), order=1).astype(np.float16))
    return out


def splat(shape, r, c, v):
    r, c = np.round(r).astype(int), np.round(c).astype(int)
    m = (r >= 0) & (r < shape[0]) & (c >= 0) & (c < shape[1]) & np.isfinite(v)
    s, n = np.zeros(shape, np.float32), np.zeros(shape, np.float32)
    np.add.at(s, (r[m], c[m]), v[m])
    np.add.at(n, (r[m], c[m]), 1)
    return np.where(n > 0, s / np.maximum(n, 1), np.nan)


def pack(x):
    return np.where(np.isfinite(x), np.round(x * 100), 0).astype(np.uint16)


def labelled_scene(t, band):
    box = (BANDS_LAT[band], LON)
    x, pix = native(t, box)
    lat, lon = grid(*box, PARAMS["res"])
    h9 = geo.himawari(t, 13, *box)
    g18 = geo.goes(t, *box)
    height, _, valid = stereo(h9, g18, lat, lon)
    bt0 = h9.sample(lat, lon, 0.0)
    fill = np.where(valid, height, np.clip((300 - bt0) / 6.5, 0, 17))
    bcm = geo.goes(t, *box, product="ABI-L2-ACMF", var="BCM").sample(lat, lon, fill, order=0)
    shape = x.shape[1:]
    r, c = pix(lat, lon, fill)
    cm = splat(shape, r, c, bcm)
    lab = splat(shape, r, c, np.where(valid & (bcm == 1) & (height > -0.5), height, np.nan))
    acha = geo.goes(t, *box, product="ABI-L2-ACHA2KMF", var="HT").sample(lat, lon, fill, order=0) / 1000
    ach = splat(shape, r, c, np.where(np.isfinite(lab[np.clip(np.round(r).astype(int), 0, shape[0] - 1),
                                                    np.clip(np.round(c).astype(int), 0, shape[1] - 1)]), acha, np.nan))
    la, cz = geometry(pix, shape, box)
    return dict(x=pack(x), lat=la, cz=cz, h=lab.astype(np.float16), acha=ach.astype(np.float16),
                cm=np.where(np.isfinite(cm), cm >= 0.5, -1).astype(np.int8))


def main(split):
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    cases = {"train": TRAIN, "val": VAL, "test": TEST}[split]
    os.makedirs(f"{OUT}/{split}", exist_ok=True)
    for i, (t, band) in enumerate(cases):
        if i % n != SHARD:
            continue
        path = f"{OUT}/{split}/{i:02d}.npz"
        if os.path.exists(path):
            continue
        try:
            s = labelled_scene(t, band)
            np.savez(path, **s)
            print(split, i, t, band, "labels", int(np.isfinite(s["h"]).sum()), flush=True)
        except Exception as e:  # a missing satellite file drops the scene; it is logged, not replaced
            print("FAILED", split, i, t, band, repr(e), flush=True)
        shutil.rmtree(f"/tmp/sfcache{SHARD}", ignore_errors=True)


if __name__ == "__main__":
    main(sys.argv[1])
