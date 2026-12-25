"""FY-4B AGRI L1 (full-disk HDF5 from NSMC) -> equirectangular PNG + bounds for the web overlay.

    python -m satfusion_pipeline.fy4b FILE.HDF --channel 13 --box 70,-10,140,60 --out fy4b.png

NOT yet run on a real FY-4B file (NSMC needs registration). The geometry is checked against a
synthetic file in tests/test_fy4b.py; verify coastlines on the first real file.
"""
import argparse

import h5py
import numpy as np
from PIL import Image

from .geo import Disk

GRIDS = {2748: (10233137, 1373.5), 5496: (20466274, 2747.5), 10992: (40932549, 5495.5)}


def load(path, channel=13, sub_lon=105.0):
    with h5py.File(path, "r") as f:
        dn = f[f"Data/NOMChannel{channel:02d}"][:]
        lut = f[f"Calibration/CALChannel{channel:02d}"][:].astype(np.float32)
    if dn.shape[0] not in GRIDS or dn.shape[0] != dn.shape[1]:
        raise ValueError(f"expected a full-disk grid, got {dn.shape}")
    cfac, coff = GRIDS[dn.shape[0]]
    bad = dn >= len(lut)
    val = lut[np.where(bad, 0, dn)]
    val[bad | (val >= 65000)] = np.nan

    def pix(sx, sy, sz):
        x = np.degrees(np.arctan2(sy, sx))
        y = np.degrees(np.arcsin(sz / np.sqrt(sx**2 + sy**2 + sz**2)))
        return coff - y * cfac / 65536, coff + x * cfac / 65536

    return Disk(val, sub_lon, pix)


def main():
    a = argparse.ArgumentParser()
    a.add_argument("file")
    a.add_argument("--channel", type=int, default=13)
    a.add_argument("--box", default="70,-10,140,60", help="west,south,east,north")
    a.add_argument("--sub-lon", type=float, default=105.0, help="FY-4B nominal longitude")
    a.add_argument("--res", type=float, default=0.05)
    a.add_argument("--out", default="fy4b.png")
    o = a.parse_args()
    w, s, e, n = map(float, o.box.split(","))
    lat, lon = np.meshgrid(np.arange(n, s, -o.res), np.arange(w, e, o.res), indexing="ij")
    x = load(o.file, o.channel, o.sub_lon).sample(lat, lon)
    ir = o.channel >= 7
    y = (300 - x) / 110 if ir else x ** 0.6
    img = (np.nan_to_num(np.clip(y, 0, 1)) * 255).astype(np.uint8)
    alpha = np.where(np.isfinite(x), 255, 0).astype(np.uint8)
    Image.fromarray(np.stack([img, img, img, alpha], -1)).save(o.out)
    print(f"wrote {o.out}; web overlay bounds: {w}, {s}, {e}, {n}")


if __name__ == "__main__":
    main()
