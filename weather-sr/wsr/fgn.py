"""Download real WeatherNext 2 (FGN) 2022 forecasts plus verifying analyses.

The public WeatherBench2 zarr keeps all 64 members of one (init, lead) in a single
~200 MB chunk. The chunk is Blosc/LZ4 with 512 KB internal blocks, so only the
blocks holding the `MEMBER_IDS` members and the needed latitude rows are
fetched with HTTP range requests (about 1/15 of the data).

    python -m wsr.fgn --out /tmp/fgn

Forecasts: CC BY 4.0, Copyright Google LLC (datasets/fgn/LICENSE in the bucket).
"""
import argparse
import os
import struct
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime

import numpy as np
from numcodecs import Blosc

from .data import HEIGHT, OFFSET, REGIONS, SCALE, VARS, WIDTH, _session, region_index

BASE = "https://storage.googleapis.com/weatherbench2/datasets"
FGN = f"{BASE}/fgn/2022-1440x721.zarr"
T0 = f"{BASE}/hres_t0/2016-2022-6h-1440x721.zarr"
ERA5 = f"{BASE}/era5/1959-2023_01_10-wb13-6h-1440x721.zarr"
# Positions along the `sample` axis. The 64 members are 4 independently trained seeds x 16
# samples (the sample ids read 0..15 four times), so take two from every seed.
MEMBER_IDS = [0, 1, 16, 17, 32, 33, 48, 49]
MEMBERS = len(MEMBER_IDS)
LEADS = [24, 72, 120]  # hours
STRIDE = 9  # in 6 h steps; 9 is odd so all four init hours are sampled
NY, NX = 721, 1440


def get(url, start=None, end=None):
    headers = {} if start is None else {"Range": f"bytes={start}-{end - 1}"}
    for attempt in range(5):
        try:
            r = _session.get(url, headers=headers, timeout=90)
            r.raise_for_status()
            return r.content
        except Exception:
            if attempt == 4:
                raise


def coordinate(store, name):
    return np.frombuffer(Blosc().decode(get(f"{store}/{name}/0")), "<f4")


def partial_chunk(url, members, row0, row1):
    """Return float32 [members, row1 - row0, NX] from a [64, 1, NY, NX] blosc chunk."""
    head = get(url, 0, 16)
    nbytes, blocksize, cbytes = struct.unpack("<iii", head[4:16])
    nblocks = (nbytes + blocksize - 1) // blocksize
    starts = np.frombuffer(get(url, 16, 16 + 4 * nblocks), "<i4")
    order = np.sort(starts)
    ends = dict(zip(order.tolist(), order[1:].tolist() + [cbytes]))
    out = np.empty((len(members), row1 - row0, NX), np.float32)
    for slot, m in enumerate(members):
        lo = (m * NY + row0) * NX * 4
        hi = (m * NY + row1) * NX * 4
        b0, b1 = lo // blocksize, (hi - 1) // blocksize + 1
        assert b1 < nblocks  # never touch the short final block
        spans = [(int(starts[b]), ends[int(starts[b])]) for b in range(b0, b1)]
        # one request if the blocks are (nearly) contiguous, otherwise one per block
        first, last = min(s for s, _ in spans), max(e for _, e in spans)
        if last - first <= 1.3 * sum(e - s for s, e in spans):
            blob = get(url, first, last)
            pieces = [blob[s - first:e - first] for s, e in spans]
        else:
            pieces = [get(url, s, e) for s, e in spans]
        offsets, pos = [], 16 + 4 * len(pieces)
        for piece in pieces:
            offsets.append(pos)
            pos += len(piece)
        buf = (head[:4] + struct.pack("<iii", len(pieces) * blocksize, blocksize, pos)
               + np.array(offsets, "<i4").tobytes() + b"".join(pieces))
        raw = Blosc().decode(buf)
        out[slot] = np.frombuffer(raw, "<f4", (row1 - row0) * NX, lo - b0 * blocksize).reshape(-1, NX)
    return out


def quantise(x, c):
    q = np.round((x - OFFSET[c]) / SCALE[c])
    assert np.isfinite(q).all() and np.abs(q).max() < 32767
    return q.astype(np.int16)


def steps_before_2022(year):
    return int((datetime(2022, 1, 1) - datetime(year, 1, 1)).total_seconds() // 3600 // 6)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", default="/tmp/fgn")
    p.add_argument("--threads", type=int, default=16)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)

    lat, lon = coordinate(FGN, "lat"), coordinate(FGN, "lon")  # ascending latitude
    index = {r: region_index(lat, lon, r) for r in REGIONS}
    row0 = min(rows.min() for rows, _ in index.values())
    row1 = max(rows.max() for rows, _ in index.values()) + 1
    # HRES-t0 and ERA5 may order latitude differently from FGN
    other = {}
    for name, store in [("t0", T0), ("era5", ERA5)]:
        la, lo = coordinate(store, "latitude"), coordinate(store, "longitude")
        other[name] = {r: region_index(la, lo, r) for r in REGIONS}

    inits = np.arange(0, 1460 - max(LEADS) // 6, STRIDE)  # 6 h steps since 2022-01-01
    np.savez(f"{a.out}/index.npz", inits=inits, leads=np.array(LEADS))
    shape = (len(inits), len(LEADS))
    out = {}
    for r in REGIONS:
        def new(kind, extra, region=r):
            return np.lib.format.open_memmap(f"{a.out}/{kind}_{region}.npy", "w+", np.int16,
                                             shape + extra + (4, HEIGHT, WIDTH))
        out[r] = {"fc": new("fc", (MEMBERS,)), "t0": new("t0", ()), "era5": new("era5", ())}
    offsets = {"t0": steps_before_2022(2016), "era5": steps_before_2022(1959)}

    def one(job):
        n, k, c = job
        step = LEADS[k] // 6
        f = partial_chunk(f"{FGN}/{VARS[c]}/{inits[n]}.0.{step - 1}.0.0", MEMBER_IDS, row0, row1)
        for r, (rows, cols) in index.items():
            out[r]["fc"][n, k, :, c] = quantise(f[:, rows - row0][:, :, cols], c)
        for name, store in [("t0", T0), ("era5", ERA5)]:
            url = f"{store}/{VARS[c]}/{inits[n] + step + offsets[name]}.0.0"
            g = np.frombuffer(Blosc().decode(get(url)), "<f4").reshape(NY, NX)
            for r in REGIONS:
                rows, cols = other[name][r]
                out[r][name][n, k, c] = quantise(g[np.ix_(rows, cols)], c)

    jobs = [(n, k, c) for n in range(len(inits)) for k in range(len(LEADS)) for c in range(4)]
    with ThreadPoolExecutor(a.threads) as ex:
        for i, _ in enumerate(ex.map(one, jobs)):
            if (i + 1) % 50 == 0:
                print(f"{i + 1}/{len(jobs)}", flush=True)
    for d in out.values():
        for m in d.values():
            m.flush()
    open(f"{a.out}/done", "w").write("ok")


if __name__ == "__main__":
    main()
