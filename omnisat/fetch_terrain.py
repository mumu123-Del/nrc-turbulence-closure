"""3-D terrain detail around every station from the Copernicus 30 m DEM (public AWS bucket).

Features (metres / km-scale): station height minus the mean of the 0.05 degree WeatherNext 3 cell, minus the
~15 km mean; relief (std) of both; water fraction of both.   python fetch_terrain.py
"""
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import rasterio
from rasterio.windows import from_bounds

from common import DATA, stations

ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="1",
           GDAL_HTTP_TIMEOUT="60")
HALF = 0.075          # degrees: ~15 km box
N = 180               # output pixels across the box (~90 m)


def tile(la, lo):
    name = (f"Copernicus_DSM_COG_10_{'N' if la >= 0 else 'S'}{abs(la):02d}_00_"
            f"{'E' if lo >= 0 else 'W'}{abs(lo):03d}_00_DEM")
    return f"https://copernicus-dem-30m.s3.amazonaws.com/{name}/{name}.tif"


def box(lat, lon, half, n):
    """DEM resampled on a regular n x n grid over [lat±half, lon±half]; tiles absent from the bucket are sea (0 m)."""
    ys = lat + half - (np.arange(n) + 0.5) * 2 * half / n
    xs = lon - half + (np.arange(n) + 0.5) * 2 * half / n
    out = np.zeros((n, n), np.float32)
    for la in range(int(np.floor(ys.min())), int(np.floor(ys.max())) + 1):
        for lo in range(int(np.floor(xs.min())), int(np.floor(xs.max())) + 1):
            try:
                with rasterio.open(tile(la, lo)) as d:
                    b = d.bounds
                    w, e = max(b.left, lon - half), min(b.right, lon + half)
                    s, t = max(b.bottom, lat - half), min(b.top, lat + half)
                    iy, ix = np.nonzero((ys >= la) & (ys < la + 1))[0], np.nonzero((xs >= lo) & (xs < lo + 1))[0]
                    if e <= w or t <= s or not len(iy) or not len(ix):
                        continue
                    a = d.read(1, window=from_bounds(w, s, e, t, d.transform), out_shape=(len(iy), len(ix)))
                    out[np.ix_(iy, ix)] = a
            except rasterio.errors.RasterioIOError as err:
                if "404" not in str(err):
                    raise
    return out


def features(s):
    with rasterio.Env(**ENV):
        a = box(s["lat"], s["lon"], HALF, N)
    # WeatherNext 3 cell: centre on the 0.05 degree grid nearest to the station
    cy, cx = round(s["lat"] / 0.05) * 0.05, round(s["lon"] / 0.05) * 0.05
    px = 2 * HALF / N
    r = int(round((s["lat"] + HALF - cy) / px))
    c = int(round((cx - s["lon"] + HALF) / px))
    k = int(round(0.025 / px))
    cell = a[max(r - k, 0):r + k, max(c - k, 0):c + k]
    z = s["elev"]
    return [(z - cell.mean()) / 100, cell.std() / 100, (np.abs(cell) < 0.5).mean(),
            (z - a.mean()) / 200, a.std() / 200, (np.abs(a) < 0.5).mean()]


def main():
    def one(s):
        try:
            return features(s)
        except Exception as e:
            print("FAILED", s["id"], repr(e)[:120], flush=True)
            return [np.nan] * 6

    with ThreadPoolExecutor(6) as ex:
        a = np.array(list(ex.map(one, stations())), np.float32)
    np.save(f"{DATA}/terrain.npy", a)
    print("done", np.isfinite(a).mean(), np.nanmean(np.abs(a), 0))


if __name__ == "__main__":
    main()
