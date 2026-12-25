"""Raindrop size distributions (NOAA PSL OTT Parsivel) paired with GOES-18 16-band patches.   python fetch_dsd.py

Per site and hour (first 20 minutes): rain rate, mass-weighted mean drop diameter Dm and log10 Nw from the 32-bin
drop counts, and the 32x32 ABI patch of the scan that starts in the same hour (around HH:01).
"""
import calendar
import datetime as dt
import io
import re
from concurrent.futures import ThreadPoolExecutor

import h5py
import numpy as np
import requests

from common import DATA
from fetch_sat import P, crop, geo, get

SITES = {"bby": (38.3191, -123.0728), "str": (38.5154, -122.8022), "mdt": (38.7456, -122.7112),
         "lgs": (37.2616, -122.1329), "tci": (38.10, -121.65)}
MONTHS = {"train": [(2024, m) for m in (1, 2, 3, 11, 12)], "test": [(2025, m) for m in (1, 2, 3)]}
N_HOURS = {"train": 360, "test": 240}
D = np.array([.062, .187, .312, .437, .562, .687, .812, .937, 1.062, 1.187, 1.375, 1.625, 1.875, 2.125, 2.375, 2.75,
              3.25, 3.75, 4.25, 4.75, 5.5, 6.5, 7.5, 8.5, 9.5, 11, 13, 15, 17, 19, 21.5, 24.5])
DD = np.array([.125] * 10 + [.25] * 5 + [.5] * 5 + [1.] * 5 + [2.] * 5 + [3.] * 2)
V = np.clip(9.65 - 10.3 * np.exp(-0.6 * D), 0.1, None)  # Atlas et al. terminal velocity, m/s
AREA = 0.0054  # Parsivel sampling area, m2


def hour_stats(site, t):
    doy, yy = t.timetuple().tm_yday, t.year % 100
    url = (f"https://downloads.psl.noaa.gov/psd2/data/realtime/DisdrometerParsivel/Stats/{site}/{t.year}/{doy:03d}/"
           f"{site}{yy:02d}{doy:03d}{t.hour:02d}_stats.txt")
    try:
        r = requests.get(url, timeout=40)
        if not r.ok:
            return None
    except requests.RequestException:
        return None
    counts, rates, secs = np.zeros(32), [], 0
    for line in r.text.split("\n"):
        m = re.match(r"(\d\d):\d\d:\d+-", line)
        if not m or int(m.group(1)) >= 20:
            continue
        v = line.split()[1:]
        if len(v) < 38:
            continue
        counts += np.array(v[:32], float)
        rates.append(float(v[36]))
        secs += 120
    if not rates:
        return None
    c = counts.copy()
    c[:2] = 0
    rate = float(np.mean(rates))
    dm = lognw = np.nan
    if rate > 0.1 and c.sum() >= 30:
        nd = c / (V * AREA * secs * DD)  # m^-3 mm^-1
        m3, m4 = (nd * D**3 * DD).sum(), (nd * D**4 * DD).sum()
        dm = m4 / m3
        lwc = np.pi / 6 * 1e-3 * m3  # g m^-3
        lognw = np.log10(4**4 / np.pi / 1.0 * 1e3 * lwc / dm**4)
    return rate, dm, lognw


def patches(t):
    xml = get("https://noaa-goes18.s3.amazonaws.com/",
              params={"list-type": 2, "prefix": f"ABI-L2-MCMIPC/{t:%Y/%j/%H}/"}).text
    keys = sorted(re.findall(r"<Key>([^<]+)</Key>", xml))
    raw = get(f"https://noaa-goes18.s3.amazonaws.com/{keys[0]}").content
    lat = np.array([v[0] for v in SITES.values()])
    lon = np.array([v[1] for v in SITES.values()])
    out = np.full((len(SITES), 16, P, P), np.nan, np.float32)
    with h5py.File(io.BytesIO(raw), "r") as f:
        x, y = geo._scaled(f["x"]).astype(np.float64), geo._scaled(f["y"]).astype(np.float64)
        sx, sy, sz = geo.view_angles(lat, lon, 0.0, float(geo._attr(f["goes_imager_projection"], "longitude_of_projection_origin")))
        col = (np.arcsin(sy / np.sqrt(sx**2 + sy**2 + sz**2)) - x[0]) / ((x[-1] - x[0]) / (len(x) - 1))
        row = (np.arctan2(sz, sx) - y[0]) / ((y[-1] - y[0]) / (len(y) - 1))
        for b in range(16):
            a = geo._scaled(f[f"CMI_C{b + 1:02d}"])
            for n in range(len(SITES)):
                out[n, b] = crop(a, row[n], col[n])
    return out


def main():
    rng = np.random.default_rng(7)
    store = {}
    for split, months in MONTHS.items():
        hours = [dt.datetime(y, m, d, h) for y, m in months for d in range(1, calendar.monthrange(y, m)[1] + 1)
                 for h in range(0, 24)]
        jobs = [(s, t) for t in hours for s in SITES]
        with ThreadPoolExecutor(24) as ex:
            res = dict(zip(jobs, ex.map(lambda j: hour_stats(*j), jobs)))
        rain = [t for t in hours if any(res[s, t] and res[s, t][0] > 0.1 for s in SITES)]
        dry = [t for t in hours if t not in set(rain) and sum(res[s, t] is not None for s in SITES) >= 3]
        n = N_HOURS[split]
        sel = sorted([rain[i] for i in rng.permutation(len(rain))[:n * 2 // 3]] +
                     [dry[i] for i in rng.permutation(len(dry))[:n // 3]])
        print(split, "files", sum(v is not None for v in res.values()), "rain hours", len(rain), "selected", len(sel), flush=True)

        def safe(t):
            try:
                return patches(t)
            except Exception as e:
                print("FAILED", t, repr(e)[:100], flush=True)
                return np.full((len(SITES), 16, P, P), np.nan, np.float32)

        with ThreadPoolExecutor(2) as ex:
            xs = []
            for i, a in enumerate(ex.map(safe, sel)):
                xs.append(a.astype(np.float16))
                if i % 50 == 0:
                    print(split, "sat", i, flush=True)
        y = np.array([[res[s, t] if res[s, t] else (np.nan,) * 3 for s in SITES] for t in sel], np.float32)
        store[f"{split}_x"], store[f"{split}_y"] = np.stack(xs), y
        store[f"{split}_t"] = np.array([int(t.replace(tzinfo=dt.timezone.utc).timestamp()) for t in sel])
    np.savez(f"{DATA}/dsd.npz", sites=np.array(list(SITES)), **store)
    print("done")


if __name__ == "__main__":
    main()
