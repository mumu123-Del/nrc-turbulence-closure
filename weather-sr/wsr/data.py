"""Download real ERA5 crops from the public WeatherBench2 0.25 degree zarr store.

Only HTTP + blosc are needed (no gcsfs/xarray). Each global time chunk is
decompressed, cropped to the requested regions and quantised to int16.

    python -m wsr.data --out /tmp/wsr-data
"""
import argparse
import json
import os
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta

import numpy as np
import requests
from numcodecs import Blosc

STORE = ("https://storage.googleapis.com/weatherbench2/datasets/era5/"
         "1959-2023_01_10-wb13-6h-1440x721.zarr")
VARS = ["2m_temperature", "10m_u_component_of_wind",
        "10m_v_component_of_wind", "mean_sea_level_pressure"]
# Fixed quantisation: value = raw * scale + offset (error <= scale / 2).
SCALE = np.array([0.005, 0.003, 0.003, 0.5], np.float32)
OFFSET = np.array([270.0, 0.0, 0.0, 100000.0], np.float32)
HEIGHT, WIDTH = 192, 288  # multiples of the downscaling factor 6
REGIONS = {  # (southern latitude, western longitude)
    "eastasia": (10.0, 70.0),
    "europe": (24.0, -24.0),
    "namerica": (20.0, -130.0),
}
SPLITS = {  # name: (start, end, stride in 6 h steps, regions)
    "train": ("2015-01-01", "2019-01-01", 7, ["eastasia"]),
    "val": ("2019-01-01", "2020-01-01", 15, ["eastasia"]),
    "test": ("2020-01-01", "2022-01-01", 13, ["eastasia", "europe", "namerica"]),
}

_session = requests.Session()
_session.mount("https://", requests.adapters.HTTPAdapter(pool_maxsize=64, max_retries=5))


def fetch(key):
    r = _session.get(f"{STORE}/{key}", timeout=60)
    r.raise_for_status()
    return Blosc().decode(r.content)


def grid():
    lat = np.frombuffer(fetch("latitude/0"), np.float32)
    lon = np.frombuffer(fetch("longitude/0"), np.float32)
    return lat, lon


def region_index(lat, lon, name):
    """Row indices (south to north) and column indices (west to east)."""
    south, west = REGIONS[name]
    rows = [int(np.argmin(np.abs(lat - (south + 0.25 * i)))) for i in range(HEIGHT)]
    cols = [int(np.argmin(np.abs(lon - ((west + 0.25 * j) % 360)))) for j in range(WIDTH)]
    return np.array(rows), np.array(cols)


def time_index(date):
    d = datetime.fromisoformat(date) - datetime(1959, 1, 1)
    return int(d.total_seconds() // 3600 // 6)


def timestamp(index):
    return datetime(1959, 1, 1) + timedelta(hours=6 * int(index))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="data")
    p.add_argument("--threads", type=int, default=12)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lat, lon = grid()
    index = {r: region_index(lat, lon, r) for r in REGIONS}

    for r, (rows, cols) in index.items():
        static = []
        for v in ["geopotential_at_surface", "land_sea_mask"]:
            f = np.frombuffer(fetch(f"{v}/0.0"), np.float32).reshape(721, 1440)
            static.append(f[np.ix_(rows, cols)])
        static[0] = static[0] / 9.80665  # surface height in metres
        np.savez_compressed(f"{a.out}/static_{r}.npz", z=static[0], lsm=static[1],
                            lat=lat[rows], lon=lon[cols])

    for split, (start, end, stride, regions) in SPLITS.items():
        times = np.arange(time_index(start), time_index(end), stride)
        out = {r: np.lib.format.open_memmap(f"{a.out}/{split}_{r}.npy", "w+", np.int16,
                                            (len(times), len(VARS), HEIGHT, WIDTH))
               for r in regions}

        def one(job):
            n, c = job
            f = np.frombuffer(fetch(f"{VARS[c]}/{times[n]}.0.0"), np.float32).reshape(721, 1440)
            for r in regions:
                rows, cols = index[r]
                q = np.round((f[np.ix_(rows, cols)] - OFFSET[c]) / SCALE[c])
                assert np.isfinite(q).all() and np.abs(q).max() < 32767, (split, n, c)
                out[r][n, c] = q

        with ThreadPoolExecutor(a.threads) as ex:
            list(ex.map(one, [(n, c) for n in range(len(times)) for c in range(len(VARS))]))
        for m in out.values():
            m.flush()
        np.save(f"{a.out}/{split}_times.npy", times)
        print(split, len(times), "samples", regions, flush=True)

    json.dump({"store": STORE, "variables": VARS, "splits": SPLITS, "regions": REGIONS},
              open(f"{a.out}/manifest.json", "w"), indent=1)


if __name__ == "__main__":
    main()
