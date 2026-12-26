"""TC PRIMED's GPROF snowWaterContent is entirely fill, so the benchmark uses GPROF *rain* water only and is compared
with the radar below the melting layer (1-4 km).  Re-reads all radar test overpasses + 600 random training ones.
usage: python fix_gprof.py"""
import os, subprocess, multiprocessing as mp
import h5py, numpy as np
from common import Data, HGT, D as PACKED
from extract import nearest, take, q8, B

HERE = os.path.dirname(os.path.abspath(__file__))


def one(name):
    sid = name.split("_")[2]
    key = f"v01r01/final/{sid[-4:]}/{sid[:2]}/{sid[2:4]}/{name}.nc"
    tmp = f"/tmp/w/{name}.g.nc"
    out = np.zeros((12, 48, 48), np.uint8)
    try:
        subprocess.run(["curl", "-sf", "-m", "120", "--retry", "3", "-o", tmp, B + key], check=True)
        with h5py.File(tmp) as f:
            G = f["GPROF/S1"]
            ix = nearest(G["x"][()], G["y"][()], 11)
            top, rain = G["hgtTopLayer"][()], G["rainWaterContent"][()]
            for k, h in enumerate(HGT[:4]):
                v = take(np.where(rain[int(np.abs(top - h).argmin())] < 0, np.nan, rain[int(np.abs(top - h).argmin())]), ix)
                out[k] = q8(np.log1p(v), 0, np.log1p(25))
    except Exception as e:
        print("FAIL", name, repr(e)[:100], flush=True)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)
    return out


if __name__ == "__main__":
    D = Data()
    te = np.nonzero((D.split == 2) & D.radar)[0]
    tr = np.random.default_rng(0).choice(np.nonzero((D.split == 0) & D.radar)[0], 600, replace=False)
    idx = np.sort(np.concatenate([tr, te]))
    with mp.get_context("fork").Pool(8) as p:
        res = np.stack(p.map(one, D.name[idx].tolist(), 1))
    G = np.load(f"{PACKED}/gprof.npy", mmap_mode="r+")
    G[:] = 0
    G[idx] = res
    G.flush()
    np.savez_compressed(f"{HERE}/data/gprof_rain.npz", name=D.name[idx], g=res)
    print("ok", len(idx), "valid", int((res[:, 2].max((1, 2)) > 0).sum()))
