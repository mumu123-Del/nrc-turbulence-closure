"""Multi-band geostationary patches (32x32 native ~2 km pixels) around every station.

US: GOES-19 ABI MCMIPC, all 16 bands.  East Asia: Himawari-9 AHI, bands 5-16 (the 2 km ones), stored in the
matching ABI channel slots; slots 1-4 are missing there and flagged by NaN.   python fetch_sat.py
"""
import datetime as dt
import glob
import io
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
import requests

from common import DATA, epoch, inits, stations

P = 32
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "satfusion"))
os.environ["SATFUSION_CACHE"] = "/tmp/od/h9cache"
from satfusion_pipeline import geo  # noqa: E402

ST = stations()
US = [i for i, s in enumerate(ST) if s["region"] == "us"]
AS = [i for i, s in enumerate(ST) if s["region"] == "asia"]
LAT, LON = np.array([s["lat"] for s in ST]), np.array([s["lon"] for s in ST])


def get(url, **kw):
    for k in range(5):
        try:
            r = requests.get(url, timeout=120, **kw)
            r.raise_for_status()
            return r
        except Exception:
            if k == 4:
                raise
            time.sleep(2 * (k + 1))


def crop(a, r, c):
    out = np.full((P, P), np.nan, np.float32)
    r0, c0 = int(round(float(r))) - P // 2, int(round(float(c))) - P // 2
    ys, xs = max(0, -r0), max(0, -c0)
    ye, xe = min(P, a.shape[0] - r0), min(P, a.shape[1] - c0)
    if ye > ys and xe > xs:
        out[ys:ye, xs:xe] = a[r0 + ys:r0 + ye, c0 + xs:c0 + xe]
    return out


def goes19(t):
    """Latest CONUS scan that started at least 10 minutes before t."""
    lim = t - dt.timedelta(minutes=10)
    for back in (0, 1):
        h = lim - dt.timedelta(hours=back)
        xml = get("https://noaa-goes19.s3.amazonaws.com/",
                  params={"list-type": 2, "prefix": f"ABI-L2-MCMIPC/{h:%Y/%j/%H}/"}).text
        keys = [k for k in re.findall(r"<Key>([^<]+)</Key>", xml)
                if re.search(r"_s(\d{11})", k).group(1) <= f"{lim:%Y%j%H%M}"]
        if keys:
            break
    raw = get(f"https://noaa-goes19.s3.amazonaws.com/{max(keys)}").content
    out = np.full((len(US), 16, P, P), np.nan, np.float32)
    with h5py.File(io.BytesIO(raw), "r") as f:
        x, y = geo._scaled(f["x"]).astype(np.float64), geo._scaled(f["y"]).astype(np.float64)
        sub = float(geo._attr(f["goes_imager_projection"], "longitude_of_projection_origin"))
        sx, sy, sz = geo.view_angles(LAT[US], LON[US], 0.0, sub)
        col = (np.arcsin(sy / np.sqrt(sx**2 + sy**2 + sz**2)) - x[0]) / ((x[-1] - x[0]) / (len(x) - 1))
        row = (np.arctan2(sz, sx) - y[0]) / ((y[-1] - y[0]) / (len(y) - 1))
        for b in range(16):
            a = geo._scaled(f[f"CMI_C{b + 1:02d}"])
            for n in range(len(US)):
                out[n, b] = crop(a, row[n], col[n])
    return out


def himawari9(t):
    # full disk every 10 minutes, with fixed housekeeping gaps (02:40, 14:40): step back until one exists
    for back in (20, 30, 40):
        try:
            return _himawari9(t - dt.timedelta(minutes=back))
        except requests.HTTPError:
            if back == 40:
                raise


def _himawari9(t):
    out = np.full((len(AS), 16, P, P), np.nan, np.float32)
    box = ((float(LAT[AS].min()) - 0.5, float(LAT[AS].max()) + 0.5), (float(LON[AS].min()) - 0.5, float(LON[AS].max()) + 0.5))

    def band(b):
        d = geo.himawari(t, b, *box)
        r, c = d._pix(*geo.view_angles(LAT[AS], LON[AS], 0.0, d.sub_lon))
        for n in range(len(AS)):
            out[n, b - 1] = crop(d.data, r[n], c[n])

    with ThreadPoolExecutor(4) as ex:
        list(ex.map(band, range(5, 17)))
    for f in glob.glob(f"/tmp/od/h9cache/h9/HS_H09_{t:%Y%m%d_%H%M}_*"):
        os.remove(f)
    return out


def pack(a):
    """int16: reflectance x 10000 (slots 1-6), brightness temperature x 50 (7-16); -32768 = missing."""
    k = np.array([10000] * 6 + [50] * 10, np.float32)[None, :, None, None]
    v = np.clip(a * k, -32000, 32000)
    return np.where(np.isfinite(v), np.round(v), -32768).astype(np.int16)


def one(job):
    region, t = job
    path = f"{DATA}/sat/{region}_{epoch(t)}.npy"
    if os.path.exists(path):
        return
    try:
        np.save(path, pack(goes19(t) if region == "us" else himawari9(t)))
    except Exception as e:  # a missing scan stays missing
        print("FAILED", region, t, repr(e)[:150], flush=True)


def main(region, shard=0, nshard=1, threads=3):
    os.makedirs(f"{DATA}/sat", exist_ok=True)
    # same evenly-spread (bit-reversed) order as fetch_wn3.py, so a truncated download stays balanced
    vdc = lambda i: int(f"{i:016b}"[::-1], 2)
    keyed = [(vdc(i), r, t) for r, k in enumerate(("test", "train", "val")) for i, t in enumerate(inits(k))]
    jobs = [(region, t - dt.timedelta(hours=h)) for _, _, t in sorted(keyed)[shard::nshard] for h in (0, 1)]
    t0 = time.time()
    with ThreadPoolExecutor(threads) as ex:
        for i, _ in enumerate(ex.map(one, jobs)):
            if i % 10 == 0:
                print(region, i, len(jobs), f"{time.time() - t0:.0f}s", flush=True)
    print("done", region)


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
