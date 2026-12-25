"""Fine-scale surface description of each station from polar orbiters (summer 2025, before all test data):
Sentinel-2 L2A (NDVI, NDWI, NDBI, brightness at 300 m and 3 km) and Landsat 8/9 surface temperature
(station minus its 3 km surroundings).   python fetch_static.py
"""
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import rasterio
import requests
from rasterio.warp import transform

from common import DATA, stations

ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.TIF",
           GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="1", GDAL_HTTP_TIMEOUT="60")


def search(api, coll, s, cloud):
    q = {"collections": [coll], "intersects": {"type": "Point", "coordinates": [s["lon"], s["lat"]]},
         "datetime": "2025-05-15T00:00:00Z/2025-09-15T00:00:00Z", "limit": 40,
         "query": {cloud: {"lt": 15}}}
    f = requests.post(api, json=q, timeout=60).json()["features"]
    return sorted(f, key=lambda x: x["properties"][cloud])


def window(url, s, half):
    with rasterio.open(url) as d:
        x, y = transform("EPSG:4326", d.crs, [s["lon"]], [s["lat"]])
        r, c = d.index(x[0], y[0])
        k = max(1, int(round(half / d.res[0])))
        n = 2 * k
        return d.read(1, window=((r - k, r + k), (c - k, c + k)), boundless=True, fill_value=0,
                      out_shape=(min(n, 100), min(n, 100))).astype(np.float32)


def center(a, frac=0.1):
    n = a.shape[0]
    k = max(1, int(n * frac / 2))
    return a[n // 2 - k:n // 2 + k, n // 2 - k:n // 2 + k]


def s2(s):
    f = search("https://earth-search.aws.element84.com/v1/search", "sentinel-2-l2a", s, "eo:cloud_cover")[0]
    b = {}
    for k in ("green", "red", "nir", "swir16"):
        a = window(f["assets"][k]["href"], s, 1500)
        b[k] = np.where(a > 0, a / 10000, np.nan)
    out = []
    for sel in (center, lambda a: a):
        g, r, n, sw = (np.nanmean(sel(b[k])) for k in ("green", "red", "nir", "swir16"))
        out += [(n - r) / (n + r), (g - n) / (g + n), (sw - n) / (sw + n), (g + r + n) / 3]
    return out


def landsat(s, token):
    fs = search("https://planetarycomputer.microsoft.com/api/stac/v1/search", "landsat-c2-l2", s, "eo:cloud_cover")
    f = next(f for f in fs if "lwir11" in f["assets"])
    a = window(f["assets"]["lwir11"]["href"] + "?" + token, s, 1500)
    t = np.where(a > 0, a * 0.00341802 + 149.0, np.nan)
    return [np.nanmean(center(t)) - np.nanmean(t), np.nanstd(t)]


def main():
    st = stations()
    token = requests.get("https://planetarycomputer.microsoft.com/api/sas/v1/token/landsat-c2-l2", timeout=60).json()["token"]

    def one(s):
        out = np.full(10, np.nan, np.float32)
        with rasterio.Env(**ENV):
            try:
                out[:8] = s2(s)
            except Exception as e:
                print("s2", s["id"], repr(e)[:100], flush=True)
            try:
                out[8:] = landsat(s, token)
            except Exception as e:
                print("landsat", s["id"], repr(e)[:100], flush=True)
        return out

    res = []
    with ThreadPoolExecutor(8) as ex:
        for i, r in enumerate(ex.map(one, st)):
            res.append(r)
            if i % 25 == 0:
                print(i, len(st), flush=True)
    a = np.stack(res)
    np.save(f"{DATA}/static.npy", a)
    print("done; finite fraction", np.isfinite(a).mean(0).round(2))


if __name__ == "__main__":
    main()
