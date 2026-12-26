"""Store the assembled dataset on GitHub (branch omni-v2-data) and restore it.

    python pack.py pack DIR      DATA -> DIR/*.part*     (satellite patches quantised to int16, xz-free npz, 45 MB parts)
    python pack.py unpack DIR    DIR  -> DATA
"""
import glob
import os
import sys

import numpy as np

from common import DATA

SCALE = np.array([10000] * 6 + [50] * 10, np.float32)[:, None, None]
FILES = ("ds.npz", "obs.npz", "aero.npz", "static.npy", "terrain.npy", "dsd.npz", "dsd_prev.npz", "dsd2.npz")
SAT = ("sat", "train_x", "test_x", "train_prev", "test_prev")   # arrays with a (16, h, w) band layout
PART = 45 * 1024 * 1024


def quantise(a):
    out = np.empty(a.shape, np.int16)
    for i in range(len(a)):          # one sample at a time keeps memory low
        out[i] = _quantise(a[i])
    return out


def _quantise(a):
    v = np.clip(a.astype(np.float32) * SCALE, -32000, 32000)
    return np.where(np.isfinite(v), np.round(v), -32768).astype(np.int16)


def restore(q):
    return np.where(q == -32768, np.nan, q / SCALE).astype(np.float16)


def pack(out):
    os.makedirs(out, exist_ok=True)
    for name in FILES:
        src = f"{DATA}/{name}"
        if not os.path.exists(src):
            continue
        tmp = f"{out}/{name}"
        if name.endswith(".npz"):
            z = np.load(src)
            np.savez_compressed(tmp, **{k: quantise(z[k]) if k in SAT else z[k] for k in z.files})
        else:
            np.save(tmp, np.load(src))
        with open(tmp, "rb") as f:
            for i, block in enumerate(iter(lambda: f.read(PART), b"")):
                open(f"{tmp}.part{i:02d}", "wb").write(block)
        os.remove(tmp)


def unpack(src):
    os.makedirs(DATA, exist_ok=True)
    for name in FILES:
        parts = sorted(glob.glob(f"{src}/{name}.part*"))
        if not parts:
            continue
        with open(f"{DATA}/{name}", "wb") as f:
            for p in parts:
                f.write(open(p, "rb").read())
        if name.endswith(".npz"):
            z = np.load(f"{DATA}/{name}")
            arrays = {k: restore(z[k]) if k in SAT else z[k] for k in z.files}
            np.savez(f"{DATA}/{name}", **arrays)


if __name__ == "__main__":
    {"pack": pack, "unpack": unpack}[sys.argv[1]](sys.argv[2])
