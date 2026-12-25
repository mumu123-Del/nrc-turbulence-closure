"""Station benchmark data: METAR observations, HRES-t0 analyses and WeatherNext 2
(FGN) 2022 ensemble forecasts, all reduced to station locations.

    python -m wsr.st_data --out /tmp/st

Sources are public WeatherBench2 buckets. Only 2 m temperature is used (the one
variable both the WeatherNext 3 station head and WeatherNext 2 provide).
Writes /tmp/st/stations.npz (~100 MB), which is all `wsr.st_model` needs.
"""
import argparse
import os
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor

import numpy as np
import pyarrow.compute as pc
import pyarrow.parquet as pq
from numcodecs import Blosc

from . import fgn

METAR = f"{fgn.BASE}/metar/metar-timeNominal-by-month"
NT = 1460  # 6-hourly steps of 2022
LEADS = [6, 24, 72, 120]
STRIDE = 5  # 30 h between inits, so all four synoptic hours are sampled
MEMBER_IDS = [s + k for s in (0, 16, 32, 48) for k in range(4)]  # 4 per training seed
MIN_AVAILABILITY = 0.7
T0_START = np.datetime64("2022-01-01T00")


def metar_month(args):
    out, month = args
    path = f"{out}/metar{month}.parquet"
    if not os.path.exists(path):
        url = f"{METAR}/year=2022/month={month}/2022-{month:02d}.parquet"
        with open(path + ".part", "wb") as f:
            f.write(fgn.get(url))
        os.replace(path + ".part", path)
    t = pq.read_table(path, columns=["stationName", "latitude", "longitude", "elevation",
                                     "timeNominal", "timeObs", "temperature", "temperatureDD"])
    hours = pc.hour(t["timeNominal"])
    keep = pc.and_(pc.is_in(hours, value_set=__import__("pyarrow").array([0, 6, 12, 18])),
                   pc.is_valid(t["temperature"]))
    return t.filter(keep)


def load_metar(out):
    import pyarrow as pa
    with ThreadPoolExecutor(4) as ex:
        tables = list(ex.map(metar_month, [(out, m) for m in range(1, 13)]))
    t = pa.concat_tables(tables)
    name = np.array(t["stationName"].to_pylist())
    nominal = t["timeNominal"].to_numpy().astype("datetime64[s]")
    actual = t["timeObs"].to_numpy().astype("datetime64[s]")
    step = ((nominal - T0_START.astype("datetime64[s]")).astype(np.int64)) // 21600
    offset = (actual - nominal).astype(np.int64)
    temp = t["temperature"].to_numpy(zero_copy_only=False).astype(np.float32)
    lat = t["latitude"].to_numpy(zero_copy_only=False).astype(np.float32)
    lon = t["longitude"].to_numpy(zero_copy_only=False).astype(np.float32)
    elev = t["elevation"].to_numpy(zero_copy_only=False).astype(np.float32)
    qc_flag = np.array(t["temperatureDD"].to_pylist())
    # Causality: an observation may only be used at init time if taken no later than
    # 10 minutes after the nominal hour.  X/B are the MADIS "rejected" flags.
    ok = ((step >= 0) & (step < NT) & (offset <= 600) & (offset >= -3600)
          & (temp > 180) & (temp < 335) & np.isfinite(lat) & np.isfinite(elev)
          & ~np.isin(qc_flag, ["X", "B"]))
    idx = np.flatnonzero(ok)
    ids, sid = np.unique(name[idx], return_inverse=True)
    # for duplicates keep the report closest to the nominal time (written last)
    order = np.argsort(-np.abs(offset[idx]), kind="stable")
    obs = np.full((NT, len(ids)), np.nan, np.float32)
    obs[step[idx][order], sid[order]] = temp[idx][order]
    meta = np.full((len(ids), 3), np.nan)
    for col, v in enumerate((lat, lon, elev)):
        for s, x in zip(sid, v[idx]):
            meta[s, col] = x
    keep = ((np.isfinite(obs).mean(0) >= MIN_AVAILABILITY) & (np.abs(meta[:, 0]) <= 90)
            & (meta[:, 2] > -450) & (meta[:, 2] < 6000))
    return ids[keep], meta[keep], obs[:, keep]


class Bilinear:
    """Bilinear interpolation from a regular global grid to station points."""

    def __init__(self, lat, lon, slat, slon):
        ny, nx = len(lat), len(lon)
        fy = (slat - lat[0]) / (lat[1] - lat[0])
        fx = ((slon - lon[0]) % 360) / (lon[1] - lon[0])
        y0 = np.clip(np.floor(fy).astype(int), 0, ny - 2)
        x0 = np.floor(fx).astype(int) % nx
        wy, wx = np.clip(fy - y0, 0, 1), fx - np.floor(fx)
        self.iy = np.stack([y0, y0, y0 + 1, y0 + 1])
        self.ix = np.stack([x0, (x0 + 1) % nx, x0, (x0 + 1) % nx])
        self.w = np.stack([(1 - wy) * (1 - wx), (1 - wy) * wx, wy * (1 - wx), wy * wx]).astype(np.float32)

    def __call__(self, field):
        return (field[..., self.iy, self.ix] * self.w).sum(-2)


def decode_field(url, shape=(721, 1440)):
    return np.frombuffer(Blosc().decode(fgn.get(url)), "<f4").reshape(shape)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="/tmp/st")
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    ids, meta, obs = load_metar(a.out)
    slat, slon, elev = meta.T
    print(f"{len(ids)} stations", flush=True)

    grids = {}
    for name, store, la, lo in [("fgn", fgn.FGN, "lat", "lon"), ("t0", fgn.T0, "latitude", "longitude"),
                                ("era5", fgn.ERA5, "latitude", "longitude")]:
        grids[name] = Bilinear(fgn.coordinate(store, la), fgn.coordinate(store, lo), slat, slon)

    z = decode_field(f"{fgn.ERA5}/geopotential_at_surface/0.0") / 9.80665
    lsm = decode_field(f"{fgn.ERA5}/land_sea_mask/0.0")
    zs, ls = grids["era5"](z), grids["era5"](lsm)

    offset = fgn.steps_before_2022(2016)
    ana = np.empty((NT, len(ids)), np.float32)

    def one_t0(n):
        ana[n] = grids["t0"](decode_field(f"{fgn.T0}/2m_temperature/{n + offset}.0.0"))

    with ThreadPoolExecutor(a.threads) as ex:
        for i, _ in enumerate(ex.map(one_t0, range(NT))):
            if i % 200 == 0:
                print(f"analysis {i}/{NT}", flush=True)

    inits = np.arange(0, NT - max(LEADS) // 6, STRIDE)
    fc = np.empty((len(inits), len(LEADS), len(MEMBER_IDS), len(ids)), np.float32)

    def one_fc(job):
        n, k = job
        url = f"{fgn.FGN}/2m_temperature/{inits[n]}.0.{LEADS[k] // 6 - 1}.0.0"
        f = fgn.partial_chunk(url, MEMBER_IDS, 0, 721)
        fc[n, k] = grids["fgn"](f)

    jobs = [(n, k) for n in range(len(inits)) for k in range(len(LEADS))]
    with ThreadPoolExecutor(a.threads) as ex:
        for i, _ in enumerate(ex.map(one_fc, jobs)):
            if i % 100 == 0:
                print(f"forecast {i}/{len(jobs)}", flush=True)

    np.savez(f"{a.out}/stations.npz", ids=ids, lat=slat, lon=slon, elev=elev, orog=zs, lsm=ls,
             obs=obs, ana=ana, fc=fc, inits=inits, leads=np.array(LEADS))
    print("done", flush=True)


if __name__ == "__main__":
    main()
