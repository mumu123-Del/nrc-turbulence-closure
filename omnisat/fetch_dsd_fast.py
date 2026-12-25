"""Same selection as fetch_dsd.py (same sites, months, seed), but GOES-18 scans are decoded by worker processes and
the previous-hour patch needed for H12 is fetched in the same pass.  Writes dsd.npz and the *_prev part of dsd2.npz."""
import calendar
import datetime as dt
import io
import re
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import h5py
import numpy as np
import requests

from common import DATA, UTC
from fetch_dsd import MONTHS, N_HOURS, P, SITES, crop, geo, get, hour_stats


_S = None


class RangeFile(io.RawIOBase):
    """Seekable HTTP file with a block cache, so h5py only downloads the chunks it touches."""
    BLOCK = 1 << 18

    def __init__(self, url):
        global _S
        _S = _S or requests.Session()
        self.url, self.pos, self.cache = url, 0, {}
        r = _S.head(url, timeout=60)
        r.raise_for_status()
        self.size = int(r.headers["Content-Length"])

    def seekable(self):
        return True

    def readable(self):
        return True

    def seek(self, off, whence=0):
        self.pos = off + (0, self.pos, self.size)[whence]
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self, b):
        n = max(0, min(len(b), self.size - self.pos))
        done = 0
        while done < n:
            k, off = divmod(self.pos + done, self.BLOCK)
            if k not in self.cache:
                r = _S.get(self.url, timeout=60, headers={"Range": f"bytes={k * self.BLOCK}-{(k + 1) * self.BLOCK - 1}"})
                r.raise_for_status()
                self.cache[k] = r.content
            part = self.cache[k][off:off + n - done]
            b[done:done + len(part)] = part
            done += len(part)
        self.pos += n
        return n


def patches_range(t):
    """Value-identical to fetch_dsd.patches (checked), reading only the needed windows."""
    xml = get("https://noaa-goes18.s3.amazonaws.com/",
              params={"list-type": 2, "prefix": f"ABI-L2-MCMIPC/{t:%Y/%j/%H}/"}).text
    key = sorted(re.findall(r"<Key>([^<]+)</Key>", xml))[0]
    lat = np.array([v[0] for v in SITES.values()])
    lon = np.array([v[1] for v in SITES.values()])
    out = np.full((len(SITES), 16, P, P), np.nan, np.float32)
    with h5py.File(RangeFile(f"https://noaa-goes18.s3.amazonaws.com/{key}"), "r") as f:
        x, y = geo._scaled(f["x"]).astype(np.float64), geo._scaled(f["y"]).astype(np.float64)
        sx, sy, sz = geo.view_angles(lat, lon, 0.0, float(geo._attr(f["goes_imager_projection"],
                                                                    "longitude_of_projection_origin")))
        col = (np.arcsin(sy / np.sqrt(sx**2 + sy**2 + sz**2)) - x[0]) / ((x[-1] - x[0]) / (len(x) - 1))
        row = (np.arctan2(sz, sx) - y[0]) / ((y[-1] - y[0]) / (len(y) - 1))
        r0, r1 = max(int(row.min()) - P, 0), min(int(row.max()) + P, len(y))
        c0, c1 = max(int(col.min()) - P, 0), min(int(col.max()) + P, len(x))
        for b in range(16):
            a = geo._scaled(f[f"CMI_C{b + 1:02d}"], (slice(r0, r1), slice(c0, c1)))
            for n in range(len(SITES)):
                out[n, b] = crop(a, row[n] - r0, col[n] - c0)
    return out


def safe(t):
    for _ in range(2):
        try:
            return patches_range(t).astype(np.float16)
        except Exception as e:
            err = repr(e)[:100]
    print("FAILED", t, err, flush=True)
    return np.full((len(SITES), 16, P, P), np.nan, np.float16)


def main():
    rng = np.random.default_rng(7)
    store, prev = {}, {}
    for split, months in MONTHS.items():
        hours = [dt.datetime(y, m, d, h) for y, m in months for d in range(1, calendar.monthrange(y, m)[1] + 1)
                 for h in range(24)]
        jobs = [(s, t) for t in hours for s in SITES]
        with ThreadPoolExecutor(24) as ex:
            res = dict(zip(jobs, ex.map(lambda j: hour_stats(*j), jobs)))
        rain = [t for t in hours if any(res[s, t] and res[s, t][0] > 0.1 for s in SITES)]
        done = set(rain)
        dry = [t for t in hours if t not in done and sum(res[s, t] is not None for s in SITES) >= 3]
        n = N_HOURS[split]
        sel = sorted([rain[i] for i in rng.permutation(len(rain))[:n * 2 // 3]] +
                     [dry[i] for i in rng.permutation(len(dry))[:n // 3]])
        print(split, "rain hours", len(rain), "selected", len(sel), flush=True)
        both = [t - dt.timedelta(hours=h) for t in sel for h in (0, 1)]
        xs = []
        with ProcessPoolExecutor(4, max_tasks_per_child=200) as ex:
            for i, a in enumerate(ex.map(safe, both)):
                xs.append(a)
                if i % 50 == 0:
                    print(split, "sat", i, len(both), flush=True)
        store[f"{split}_x"], prev[f"{split}_prev"] = np.stack(xs[0::2]), np.stack(xs[1::2])
        store[f"{split}_y"] = np.array([[res[s, t] if res[s, t] else (np.nan,) * 3 for s in SITES] for t in sel],
                                       np.float32)
        store[f"{split}_t"] = np.array([int(t.replace(tzinfo=UTC).timestamp()) for t in sel])
    np.savez(f"{DATA}/dsd.npz", sites=np.array(list(SITES)), **store)
    np.savez(f"{DATA}/dsd_prev.npz", **prev)
    print("done")


if __name__ == "__main__":
    main()
