"""Store / restore the round-3 training snapshot in the repository (GitHub as the disk).

    python pack_r3.py pack        $OMNI_DATA -> data/r3/ds.part*
    python pack_r3.py unpack      data/r3 -> $OMNI_DATA   (then: python model.py && python model3.py)
"""
import glob
import io
import os
import shutil
import sys

import numpy as np

from common import DATA

R3 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "r3")
HERE = os.path.dirname(os.path.abspath(__file__))


def pack():
    buf = io.BytesIO()
    np.savez_compressed(buf, **dict(np.load(f"{DATA}/ds.npz")))
    b = buf.getvalue()
    for k in range(0, len(b), 45_000_000):
        open(f"{R3}/ds.part{k // 45_000_000:02d}", "wb").write(b[k:k + 45_000_000])
    print("packed MB", len(b) // 1e6)


def unpack():
    os.makedirs(f"{DATA}/wn3", exist_ok=True)
    open(f"{DATA}/ds.npz", "wb").write(b"".join(open(p, "rb").read() for p in sorted(glob.glob(f"{R3}/ds.part*"))))
    for p in glob.glob(f"{R3}/wn3/*.npz"):
        shutil.copy(p, f"{DATA}/wn3/")
    for p in (f"{R3}/aux_obs.npz", f"{HERE}/data/obs.npz", f"{HERE}/data/aero.npz", f"{HERE}/data/static.npy",
              f"{HERE}/data/dsd.npz"):
        if os.path.exists(p):
            shutil.copy(p, DATA)
    print("restored to", DATA)


if __name__ == "__main__":
    pack() if sys.argv[1] == "pack" else unpack()
