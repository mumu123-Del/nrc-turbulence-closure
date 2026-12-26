"""GEFS-Aerosols forecasts at the stations: AOD 550 nm (total, dust) and surface PM2.5, at t0 and t0+lead.

Only cycles that started at least 6 h before t0 are used.   python fetch_aero.py
"""
import datetime as dt
import time
from concurrent.futures import ThreadPoolExecutor

import eccodes
import numpy as np
import requests

from common import DATA, LEADS, inits, epoch, stations

ST = stations()
LAT, LON = np.array([s["lat"] for s in ST]), np.array([s["lon"] for s in ST]) % 360
W = "aerosol_wavelength >=5.45e-07"
WANT = [("AOTK", "aerosol=Total aerosol", W), ("AOTK", "aerosol=Dust dry", W), ("PMTF", "aerosol=Total aerosol", "")]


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


def decode(buf):
    g = eccodes.codes_new_from_message(buf)
    ni, nj = eccodes.codes_get(g, "Ni"), eccodes.codes_get(g, "Nj")
    lat0 = eccodes.codes_get(g, "latitudeOfFirstGridPointInDegrees")
    lon0 = eccodes.codes_get(g, "longitudeOfFirstGridPointInDegrees")
    a = eccodes.codes_get_values(g).reshape(nj, ni)
    eccodes.codes_release(g)
    sign = -1 if lat0 > 0 else 1
    i = np.round((LAT - lat0) * sign / 0.25).astype(int)
    j = np.round((LON - lon0) % 360 / 0.25).astype(int) % ni
    return a[i, j].astype(np.float32)


def valid(cycle, v):
    f = int(round((v - cycle).total_seconds() / 3600 / 3)) * 3
    url = (f"https://noaa-gefs-pds.s3.amazonaws.com/gefs.{cycle:%Y%m%d}/{cycle:%H}/chem/pgrb2ap25/"
           f"gefs.chem.t{cycle:%H}z.a2d_0p25.f{f:03d}.grib2")
    lines = get(url + ".idx").text.strip().split("\n")
    start = [int(x.split(":")[1]) for x in lines]
    out = []
    for var, sp, wl in WANT:
        k = next(n for n, x in enumerate(lines) if x.split(":")[3] == var and sp.lower() in x.lower() and wl in x)
        end = start[k + 1] - 1 if k + 1 < len(start) else ""
        out.append(decode(get(url, headers={"Range": f"bytes={start[k]}-{end}"}).content))
    return np.stack(out, 1)


def one(t0):
    c = t0 - dt.timedelta(hours=6)
    c = c.replace(hour=c.hour // 6 * 6)
    try:
        return epoch(t0), np.stack([valid(c, t0 + dt.timedelta(hours=L)) for L in (0,) + LEADS], 1)
    except Exception as e:
        print("FAILED", t0, repr(e)[:150], flush=True)
        return epoch(t0), np.full((len(ST), 1 + len(LEADS), len(WANT)), np.nan, np.float32)


def main():
    ts = [t for k in ("train", "val", "test") for t in inits(k)]
    with ThreadPoolExecutor(6) as ex:
        res = {}
        for i, (t, a) in enumerate(ex.map(one, ts)):
            res[str(t)] = a
            if i % 20 == 0:
                print(i, len(ts), flush=True)
    np.savez_compressed(f"{DATA}/aero.npz", **res)
    print("done")


if __name__ == "__main__":
    main()
