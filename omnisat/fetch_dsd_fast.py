"""Same selection as fetch_dsd.py (same sites, months, seed), but GOES-18 scans are decoded by worker processes and
the previous-hour patch needed for H12 is fetched in the same pass.  Writes dsd.npz and the *_prev part of dsd2.npz."""
import calendar
import datetime as dt
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

from common import DATA, UTC
from fetch_dsd import MONTHS, N_HOURS, P, SITES, hour_stats, patches


def safe(t):
    for _ in range(2):
        try:
            return patches(t).astype(np.float16)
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
        with ProcessPoolExecutor(2, max_tasks_per_child=40) as ex:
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
