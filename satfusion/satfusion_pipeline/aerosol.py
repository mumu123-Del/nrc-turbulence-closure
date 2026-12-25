"""Preregistered H5: advect CAMS aerosol optical depth with the 850 hPa wind for 12 h.

Data: Open-Meteo air-quality (CAMS) and historical-forecast APIs (no key). The "truth" is CAMS itself,
so this only tests consistency of the transport step, not agreement with observations.

    python -m satfusion_pipeline.aerosol
"""
import hashlib
import json
import os
import time

import numpy as np
import requests
from scipy.ndimage import map_coordinates

from .geo import CACHE

REGIONS = {"eastasia": ((20, 45), (100, 140)), "sahara_atlantic": ((5, 30), (-45, 5)),
           "north_india": ((15, 35), (65, 95))}
STARTS = ["2026-11-15", "2026-11-25", "2026-12-05", "2026-12-15"]
STEP = 2.5  # degrees


def get(url, params):
    """Cached GET that backs off when the free-tier rate limit is hit."""
    key = hashlib.sha1((url + json.dumps(params, sort_keys=True)).encode()).hexdigest()
    path = f"{CACHE}/om/{key}.json"
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    for wait in (0, 65, 65, 130, 300, 600, 900):
        time.sleep(wait)
        r = requests.get(url, params=params, timeout=120)
        if r.status_code != 429:
            break
        print("rate limited", r.text[:120], flush=True)
    r.raise_for_status()
    j = r.json()
    j = j if isinstance(j, list) else [j]
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(j, f)
    time.sleep(15)
    return j


def fields(box, date):
    lats = np.arange(box[0][0], box[0][1] + 1e-9, STEP)
    lons = np.arange(box[1][0], box[1][1] + 1e-9, STEP)
    la, lo = np.meshgrid(lats, lons, indexing="ij")
    common = dict(start_date=date, end_date=date)
    aod, u, v = [], [], []
    flat = list(zip(la.ravel(), lo.ravel()))
    for i in range(0, len(flat), 100):
        chunk = flat[i:i + 100]
        ll = dict(latitude=",".join(f"{a:g}" for a, _ in chunk), longitude=",".join(f"{b:g}" for _, b in chunk))
        q = get("https://air-quality-api.open-meteo.com/v1/air-quality", {**ll, **common, "hourly": "aerosol_optical_depth"})
        w = get("https://historical-forecast-api.open-meteo.com/v1/forecast",
                {**ll, **common, "hourly": "wind_speed_850hPa,wind_direction_850hPa", "wind_speed_unit": "ms"})
        for a, b in zip(q, w):
            aod.append(a["hourly"]["aerosol_optical_depth"])
            sp = np.array(b["hourly"]["wind_speed_850hPa"], float)
            dr = np.radians(np.array(b["hourly"]["wind_direction_850hPa"], float))
            u.append(-sp * np.sin(dr))
            v.append(-sp * np.cos(dr))
    shape = la.shape + (24,)
    return lats, lons, np.array(aod, float).reshape(shape), np.array(u).reshape(shape), np.array(v).reshape(shape)


def advect(lats, lons, field, u, v, t0, hours):
    """Backward trajectories from each grid point through hourly winds, then sample the initial field."""
    la, lo = np.meshgrid(lats, lons, indexing="ij")
    y, x = la.copy(), lo.copy()
    idx = lambda yy, xx: [(yy - lats[0]) / STEP, (xx - lons[0]) / STEP]
    for h in range(t0 + hours - 1, t0 - 1, -1):
        uu = map_coordinates(np.nan_to_num(u[..., h]), idx(y, x), order=1, mode="nearest")
        vv = map_coordinates(np.nan_to_num(v[..., h]), idx(y, x), order=1, mode="nearest")
        y -= vv * 3600 / 111_195
        x -= uu * 3600 / (111_195 * np.cos(np.radians(y)))
    return map_coordinates(field, idx(y, x), order=1, mode="nearest")


def main():
    cases = []
    for name, box in REGIONS.items():
        for date in STARTS:
            lats, lons, aod, u, v = fields(box, date)
            now, truth = aod[..., 0], aod[..., 12]
            pred = advect(lats, lons, np.nan_to_num(now), u, v, 0, 12)
            m = np.zeros(now.shape, bool)
            m[2:-2, 2:-2] = True
            m &= np.isfinite(now) & np.isfinite(truth)
            r = lambda z: float(np.sqrt(np.mean((z[m] - truth[m]) ** 2)))
            c = dict(region=name, date=date, rmse_advect=r(pred), rmse_persistence=r(now))
            cases.append(c)
            print(c, flush=True)
    wins = sum(c["rmse_advect"] < c["rmse_persistence"] for c in cases)
    out = dict(cases=cases, wins=wins, n=len(cases), H5=wins >= 9)
    print("wins", wins, "H5", out["H5"])
    json.dump(out, open("satfusion_results/aerosol_h5.json", "w"), indent=1)


if __name__ == "__main__":
    main()
