"""TC PRIMED GMI overpasses -> storm-centred 48x48 (6 km) samples, streamed: download, extract, delete.
Inputs : geostationary IR (1) + GMI microwave brightness temperatures (13).
Targets: GPM DPR 3-D precipitation water content and Ku reflectivity (wide swath), Ka+Ku reflectivity (inner swath,
         the drop-size-distribution sensitive pair).  GPROF (NASA operational retrieval) is kept as a benchmark.
usage: python extract.py list.txt outdir
"""
import os, sys, subprocess, multiprocessing as mp
import h5py, numpy as np
from scipy.spatial import cKDTree

B = "https://noaa-nesdis-tcprimed-pds.s3.amazonaws.com/"
N, DX = 48, 6.0
g = (np.arange(N) - (N - 1) / 2) * DX
GX, GY = np.meshgrid(g, g)
Q = np.stack([GX.ravel(), GY.ravel()], 1)
HGT = np.array([1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 13, 15], np.float32)
S1 = ["10.65V", "10.65H", "18.7V", "18.7H", "23.8V", "36.64V", "36.64H", "89.0V", "89.0H"]
S2 = ["166.0V", "166.0H", "183.31_3.0V", "183.31_7.0V"]


def nearest(x, y, maxd):
    """index of nearest source pixel for every grid cell, -1 if none within maxd km"""
    x, y = x.ravel(), y.ravel()
    keep = np.nonzero((np.abs(x) < 170) & (np.abs(y) < 170))[0]
    out = np.full(N * N, -1)
    if len(keep):
        d, i = cKDTree(np.stack([x[keep], y[keep]], 1)).query(Q, distance_upper_bound=maxd)
        ok = np.isfinite(d)
        out[ok] = keep[i[ok]]
    return out


def take(field, ix):
    v = np.where(ix >= 0, field.ravel()[np.maximum(ix, 0)], np.nan).reshape(N, N)
    v[v < -900] = np.nan
    return v


def q8(v, lo, hi):
    """1..255 valid, 0 missing"""
    u = np.clip((v - lo) / (hi - lo), 0, 1) * 254 + 1
    return np.where(np.isfinite(v), np.round(u), 0).astype(np.uint8)


def radar(grp, names):
    lat_ix = nearest(grp["x"][()], grp["y"][()], 4.5)
    mask = (lat_ix >= 0)
    if mask.sum() < 40:
        return None, mask
    rows = np.maximum(lat_ix, 0)
    bh = grp["binHeight"][()]
    bh = bh.reshape(bh.shape[0], -1)[:, rows]                       # [88, N*N]
    lev = np.abs(bh[:, None, :] - HGT[None, :, None]).argmin(0)     # [12, N*N]
    out = []
    for n in names:
        a = grp[n][()]
        a = a.reshape(a.shape[0], -1)[:, rows]
        v = np.take_along_axis(a, lev, 0)
        v[v < 0] = 0                                                # fill inside the swath = no echo / no water
        out.append(v.reshape(len(HGT), N, N))
    return out, mask


def extract(path):
    with h5py.File(path, "r") as f:
        md = f["overpass_storm_metadata"]
        m = {k: np.asarray(md[k][()]).ravel() for k in md}
        x = np.zeros((14, N, N), np.float32) + np.nan
        ir = f["infrared"]
        if "IRWIN" in ir:
            x[0] = take(ir["IRWIN"][()], nearest(ir["x"][()], ir["y"][()], 9))
        pm = f["passive_microwave"]
        for sw, chans, base in (("S1", S1, 1), ("S2", S2, 10)):
            ix = nearest(pm[sw]["x"][()], pm[sw]["y"][()], 11)
            for c, ch in enumerate(chans):
                x[base + c] = take(pm[sw]["TB_" + ch][()], ix)
        if np.isfinite(x[8]).mean() < 0.5:
            return None
        y = np.zeros((4, 12, N, N), np.uint8)
        mask = np.zeros((2, N, N), bool)
        gp = np.zeros((12, N, N), np.uint8)
        rr = f["radar_radiometer"] if "radar_radiometer" in f else {}
        if "KuGMI" in rr:
            r, mk = radar(rr["KuGMI"], ["precipTotWaterCont", "correctedReflectFactor_Ku"])
            if r is not None:
                mask[0] = mk.reshape(N, N)
                y[0] = np.round(np.log1p(r[0]) / np.log1p(25) * 255)
                y[1] = np.round(np.clip(r[1], 0, 63) * 4)
        if "KuKaGMI" in rr:
            r, mk = radar(rr["KuKaGMI"], ["correctedReflectFactor_Ka", "correctedReflectFactor_Ku"])
            if r is not None:
                mask[1] = mk.reshape(N, N)
                y[2] = np.round(np.clip(r[0], 0, 63) * 4)
                y[3] = np.round(np.clip(r[1], 0, 63) * 4)
        if "GPROF" in f and mask[0].any():
            G = f["GPROF/S1"]
            ix = nearest(G["x"][()], G["y"][()], 11)
            top = f["GPROF/S1/hgtTopLayer"][()]
            tot = 0
            for n in ("rainWaterContent", "snowWaterContent"):
                a = G[n][()]
                a = np.where(a < 0, np.nan, a)
                tot = tot + a
            for k, h in enumerate(HGT):
                v = take(tot[int(np.abs(top - h).argmin())], ix)
                gp[k] = q8(np.log1p(v), 0, np.log1p(25))
        xq = np.stack([q8(x[0], 150, 320)] + [q8(x[i], 60, 320) for i in range(1, 14)])
        ic = m["intensity_change"].astype(np.float32)
        meta = np.array([m["intensity"][0], m["central_min_pressure"][0], m["storm_latitude"][0],
                         m["storm_longitude"][0], m["distance_to_land"][0],
                         m.get("storm_speed_zonal_component", [0])[0],
                         m.get("storm_speed_meridional_component", [0])[0], *ic], np.float64)
        t = int(f["overpass_metadata/time"][0])
    return dict(x=xq, y=y, mask=mask, gprof=gp, meta=meta, time=t)


def one(line):
    key, size = line.split()
    name = os.path.basename(key)[:-3]
    out = f"{OUT}/{name}.npz"
    if os.path.exists(out) or os.path.exists(out + ".skip"):
        return
    tmp = f"/tmp/w/{name}.nc"
    try:
        for _ in range(3):
            subprocess.run(["curl", "-sf", "-m", "120", "-o", tmp, B + key])
            if os.path.exists(tmp) and os.path.getsize(tmp) == int(size):
                break
        r = extract(tmp)
        if r is None:
            open(out + ".skip", "w").close()
        else:
            np.savez_compressed(out, **r)
    except Exception as e:
        print("FAIL", name, repr(e)[:200], flush=True)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


if __name__ == "__main__":
    OUT = sys.argv[2]
    os.makedirs(OUT, exist_ok=True)
    lines = open(sys.argv[1]).read().split("\n")
    np.random.default_rng(0).shuffle(lines)
    import time
    t0 = time.time()
    with mp.get_context("fork").Pool(8) as p:
        for i, _ in enumerate(p.imap_unordered(one, lines, 1)):
            if i % 200 == 0:
                print(i, len(lines), round(time.time() - t0), flush=True)
    print("DONE", round(time.time() - t0))
