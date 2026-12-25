"""Dense auxiliary station network (OMNI-3).   python fetch_aux.py list | obs

The 217 evaluation stations stay frozen.  Auxiliary stations are used only for pretraining and as observation
neighbours; anything within 10 km of a held-out ("unseen") evaluation station is removed.
"""
import datetime as dt
import json
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd

from common import DATA, epoch, stations
from obs import ASIA, US, fetch, meta, spread

HERE = os.path.dirname(os.path.abspath(__file__))


def km(a_lat, a_lon, b_lat, b_lon):
    r = np.radians
    p = lambda la, lo: np.stack([np.cos(r(la)) * np.cos(r(lo)), np.cos(r(la)) * np.sin(r(lo)), np.sin(r(la))], -1)
    return 6371 * np.sqrt(((p(a_lat, a_lon)[:, None] - p(b_lat, b_lon)[None]) ** 2).sum(-1))


def make_list():
    main = stations()
    with ThreadPoolExecutor(3) as ex:
        us = sum(ex.map(meta, [f"{s}_ASOS" for s in US]), [])
        asia = sum(ex.map(meta, [f"{c}__ASOS" for c in ASIA]), [])
    asia = [a for a in asia if 22 <= a["lat"] <= 45 and 112 <= a["lon"] <= 146]
    ids = {s["id"] for s in main}
    cand = [c for c in us + asia if c["id"] not in ids]
    la, lo = np.array([c["lat"] for c in cand]), np.array([c["lon"] for c in cand])
    ml, mo = np.array([s["lat"] for s in main]), np.array([s["lon"] for s in main])
    d = km(la, lo, ml, mo)
    unseen = np.array([s["unseen"] for s in main])
    keep = (d.min(1) > 3) & (d[:, unseen].min(1) > 10)
    cand = [c for c, k in zip(cand, keep) if k]
    u = [c for c in cand if "__" not in c["network"]]
    a = [c for c in cand if "__" in c["network"]]
    sel = spread(u, 1100, 5) + spread(a, 200, 6)
    for s in sel:
        s["region"] = "asia" if "__" in s["network"] else "us"
    json.dump(sel, open(f"{HERE}/aux_stations.json", "w"))
    print("aux", len(sel), "candidates", len(cand))


def obs():
    aux = json.load(open(f"{HERE}/aux_stations.json"))
    t0, t1 = dt.datetime(2026, 6, 29), dt.datetime(2026, 12, 23)
    h0 = epoch(t0) // 3600
    nh = epoch(t1) // 3600 - h0
    arr = np.full((len(aux), nh, 5), np.nan, np.float32)
    ix = {s["id"]: i for i, s in enumerate(aux)}
    ids = [s["id"] for s in aux]
    for i in range(0, len(ids), 80):
        try:
            df = fetch(ids[i:i + 80], t0, t1)
        except RuntimeError as e:
            print("FAILED chunk", i, str(e)[:100], flush=True)
            continue
        t = pd.to_datetime(df["valid"]).astype("datetime64[s]").astype("int64")
        df["hour"] = (t + 3599) // 3600
        df = df[df["hour"] * 3600 - t < 1200].assign(t=t).sort_values("t")
        df = df.drop_duplicates(["station", "hour"], keep="last")
        d = df[df["station"].isin(ix)]
        h = d["hour"].to_numpy() - h0
        m = (h >= 0) & (h < nh)
        f2c = lambda v: (pd.to_numeric(v, errors="coerce") - 32) / 1.8
        vals = np.stack([f2c(d["tmpf"]), f2c(d["dwpf"]), pd.to_numeric(d["sknt"], errors="coerce") * 0.514444,
                         pd.to_numeric(d["p01i"], errors="coerce") * 25.4,
                         pd.to_numeric(d["alti"], errors="coerce") * 33.8639], 1).astype(np.float32)
        arr[d["station"].map(ix).to_numpy()[m], h[m]] = vals[m]
        arr[..., 0][np.abs(arr[..., 0]) > 55] = np.nan
        np.savez_compressed(f"{DATA}/aux_obs.npz", v=arr, h0=h0)
        print("chunk", i, len(df), flush=True)
        time.sleep(1)
    print("done coverage", float(np.isfinite(arr[..., 0]).mean()))


if __name__ == "__main__":
    make_list() if sys.argv[1] == "list" else obs()
