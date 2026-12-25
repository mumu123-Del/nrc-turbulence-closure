"""Station list and hourly METAR reports from the Iowa Environmental Mesonet.   python obs.py"""
import io
import json
import os
import time

import numpy as np
import pandas as pd
import requests

from common import DATA, epoch
import datetime as dt

HERE = os.path.dirname(__file__)
US = ("AL AZ AR CA CO CT DE FL GA ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA "
      "RI SC SD TN TX UT VT VA WA WV WI WY").split()
ASIA = ("JP", "KR", "TW", "CN")
N_US, N_ASIA = 170, 70


def meta(network):
    for k in range(8):
        try:
            j = requests.get(f"https://mesonet.agron.iastate.edu/geojson/network/{network}.geojson", timeout=60).json()
            break
        except Exception:
            time.sleep(3 * (k + 1))
    return [dict(id=f["properties"]["sid"], name=f["properties"]["sname"], network=network,
                 lon=f["geometry"]["coordinates"][0], lat=f["geometry"]["coordinates"][1],
                 elev=f["properties"].get("elevation") or 0) for f in j["features"]]


def spread(cands, n, seed):
    """Greedy farthest-point selection: even spatial coverage, no hand picking."""
    rng = np.random.default_rng(seed)
    p = np.array([[c["lat"], c["lon"] * np.cos(np.radians(c["lat"]))] for c in cands])
    pick = [int(rng.integers(len(p)))]
    d = ((p - p[pick[0]]) ** 2).sum(1)
    while len(pick) < min(n, len(p)):
        pick.append(int(d.argmax()))
        d = np.minimum(d, ((p - p[pick[-1]]) ** 2).sum(1))
    return [cands[i] for i in pick]


def fetch(ids, t0, t1):
    q = [("station", i) for i in ids] + [("data", v) for v in ("tmpf", "dwpf", "sknt", "p01i", "alti")]
    q += [("year1", t0.year), ("month1", t0.month), ("day1", t0.day), ("year2", t1.year), ("month2", t1.month),
          ("day2", t1.day), ("tz", "UTC"), ("format", "onlycomma"), ("report_type", "3"), ("missing", "empty")]
    for k in range(6):
        try:
            r = requests.get("https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py", params=q, timeout=300)
            if r.ok and r.text.startswith("station"):
                return pd.read_csv(io.StringIO(r.text))
        except requests.RequestException as e:
            r = e
        time.sleep(10 * (k + 1))
    raise RuntimeError(str(getattr(r, "text", r))[:200])


def main():
    us, asia = [], []
    for s in US:
        us += meta(f"{s}_ASOS")
    for c in ASIA:
        asia += meta(f"{c}__ASOS")
    asia = [a for a in asia if 22 <= a["lat"] <= 45 and 112 <= a["lon"] <= 146]
    print("candidates", len(us), len(asia))
    cand = spread(us, int(N_US * 1.4), 1) + spread(asia, int(N_ASIA * 1.6), 2)
    fixed = None
    if os.path.exists(f"{HERE}/stations.json"):  # the station list is frozen once written
        fixed = json.load(open(f"{HERE}/stations.json"))
        cand = fixed
    t0, t1 = dt.datetime(2026, 6, 29), dt.datetime(2026, 12, 23)
    frames = []
    for i in range(0, len(cand), 60):
        frames.append(fetch([c["id"] for c in cand[i:i + 60]], t0, t1))
        print("obs chunk", i, len(frames[-1]), flush=True)
        time.sleep(2)
    df = pd.concat(frames, ignore_index=True)
    t = pd.to_datetime(df["valid"]).astype("datetime64[s]").astype("int64")
    # strictly causal: hour H only takes reports issued in (H - 20 min, H]
    df["hour"] = ((t + 3599) // 3600).astype("int64")
    df = df[df["hour"] * 3600 - t < 1200].assign(t=t).sort_values("t").drop_duplicates(["station", "hour"], keep="last")
    h0 = epoch(t0) // 3600
    nh = epoch(t1) // 3600 - h0
    n_hours_ok = df.dropna(subset=["tmpf"]).groupby("station").size()
    good = [c for c in cand if n_hours_ok.get(c["id"], 0) >= 0.7 * nh]
    sel = fixed or (spread([c for c in good if "__" not in c["network"]], N_US, 3)
                    + spread([c for c in good if "__" in c["network"]], N_ASIA, 4))
    rng = np.random.default_rng(20261225)
    unseen = set(rng.choice(len(sel), len(sel) // 4, replace=False).tolist())
    for i, s in enumerate(sel if fixed is None else []):
        s["unseen"] = i in unseen
        s["region"] = "asia" if "__" in s["network"] else "us"
    arr = np.full((len(sel), nh, 5), np.nan, np.float32)
    ix = {s["id"]: i for i, s in enumerate(sel)}
    d = df[df["station"].isin(ix)]
    h = d["hour"].to_numpy() - h0
    m = (h >= 0) & (h < nh)
    f2c = lambda v: (v - 32) / 1.8
    vals = np.stack([f2c(d["tmpf"]), f2c(d["dwpf"]), d["sknt"] * 0.514444, pd.to_numeric(d["p01i"], errors="coerce") * 25.4,
                     d["alti"] * 33.8639], 1).astype(np.float32)
    arr[d["station"].map(ix).to_numpy()[m], h[m]] = vals[m]
    arr[..., 0][np.abs(arr[..., 0]) > 55] = np.nan
    np.savez_compressed(f"{DATA}/obs.npz", v=arr, h0=h0)
    json.dump(sel, open(f"{HERE}/stations.json", "w"))
    print("stations", len(sel), "us", sum(s["region"] == "us" for s in sel), "asia",
          sum(s["region"] == "asia" for s in sel), "unseen", sum(s["unseen"] for s in sel),
          "coverage", np.isfinite(arr[..., 0]).mean())


if __name__ == "__main__":
    main()
