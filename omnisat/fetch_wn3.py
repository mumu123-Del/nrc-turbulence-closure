"""WeatherNext 3 ensemble statistics at the stations, from the public dynamical.org mirror.

T2m comes from the 0.05 degree station head (WN3's strongest output at stations); wind and cloud from 0.1 degree.
Needs Python >= 3.12 and icechunk >= 2.   python fetch_wn3.py
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor

import icechunk
import numpy as np
import zarr

from common import DATA, LEADS, QS, STATS, epoch, inits, stations


def open_wn3(res):
    url = ("https://google-weathernext3.r2.dynamical.org/"
           f"google-weathernext3-forecast-48-hour-{res}-degree-virtual/v0.1.0.icechunk")
    auth = icechunk.containers_credentials({"https://wn.dynamical.org/chunks/": icechunk.Credentials.HttpAccess()})
    repo = icechunk.Repository.open(icechunk.http_storage(url), authorize_virtual_chunk_access=auth)
    return zarr.open_group(repo.readonly_session("main").store, mode="r")


def main():
    st = stations()
    lat, lon = np.array([s["lat"] for s in st]), np.array([s["lon"] for s in st]) % 360
    g5, g1 = open_wn3("0-05"), open_wn3("0-1")
    ix5 = (np.round((lat + 90) / 0.05).astype(int), np.round(lon / 0.05).astype(int) % 7200)
    ix1 = (np.round((lat + 90) / 0.1).astype(int), np.round(lon / 0.1).astype(int) % 3600)
    tix = {int(t): i for i, t in enumerate(g5["init_time"][:])}
    tix1 = {int(t): i for i, t in enumerate(g1["init_time"][:])}
    stat = {n: i for i, n in enumerate(STATS)}
    os.makedirs(f"{DATA}/wn3", exist_ok=True)
    # interleave the splits so that an interrupted run still covers all of them
    order = []
    # golden-ratio order inside each split: if the run has to stop early, what exists still spans the whole period
    lists = {k: [(k, t) for _, t in sorted((i * 0.6180339887 % 1, t) for i, t in enumerate(inits(k)))]
             for k in ("test", "train", "val")}
    n = max(len(v) for v in lists.values())
    for i in range(n):
        for k in ("test", "train", "val"):
            v = lists[k]
            if i * len(v) // n != (i - 1) * len(v) // n or i == 0:
                order.append(v[i * len(v) // n])
    k, n_shards = map(int, os.environ.get("WN3_SHARD", "0/1").split("/"))  # parallel workers
    order = order[k::n_shards]
    print("inits", len(order), flush=True)

    def read(g, tab, ix, var, t, s, lead):
        for k in range(5):
            try:
                return g[var][tab[t], stat[s], lead - 1][ix].astype(np.float32)
            except KeyError:
                break
            except Exception as e:
                print("retry", var, t, s, lead, repr(e)[:120], flush=True)
                time.sleep(2 * (k + 1))
        return np.full(len(st), np.nan, np.float32)

    t0 = time.time()
    with ThreadPoolExecutor(int(os.environ.get("WN3_THREADS", "4"))) as ex:
        for count, (split, init) in enumerate(order):
            path = f"{DATA}/wn3/{split}_{epoch(init)}.npz"
            if os.path.exists(path):
                continue
            t = epoch(init)
            if t not in tix or t - 3600 not in tix or t not in tix1:
                print("missing init", init, flush=True)
                continue
            jobs = {("t", L, q): ex.submit(read, g5, tix, ix5, "temperature_2m", t, f"p{int(q * 100)}", L)
                    for L in LEADS for q in QS}
            jobs["t_prev"] = ex.submit(read, g5, tix, ix5, "temperature_2m", t - 3600, "p50", 1)
            for L in LEADS:
                jobs["w", L] = ex.submit(read, g1, tix1, ix1, "wind_speed_10m", t, "p50", L)
                jobs["c", L] = ex.submit(read, g1, tix1, ix1, "total_cloud_cover_atmosphere", t, "p50", L)
            np.savez(path + f".{os.getpid()}.tmp.npz",
                     t=np.stack([np.stack([jobs["t", L, q].result() for q in QS], -1) for L in LEADS], 1),
                     t_prev=jobs["t_prev"].result(),
                     wind=np.stack([jobs["w", L].result() for L in LEADS], 1),
                     cloud=np.stack([jobs["c", L].result() for L in LEADS], 1))
            os.replace(path + f".{os.getpid()}.tmp.npz", path)
            print(count, split, init, f"{time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
