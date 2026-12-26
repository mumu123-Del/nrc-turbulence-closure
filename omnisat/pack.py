"""Publish / restore the processed train+val inputs so the next round can retrain without re-downloading.

    python pack.py          writes data/trainval_inputs.npz from $OMNI_DATA/ds.npz and obs.npz
To retrain from committed files alone, set model.Data = pack.load (uses results/test_inputs.npz as the test part).
"""
import os

import numpy as np

import model as M

HERE = os.path.dirname(os.path.abspath(__file__))


def load():
    """Full Data object (train, val, test) from committed files only."""
    a = np.load(f"{HERE}/data/trainval_inputs.npz")
    b = np.load(f"{HERE}/results/test_inputs.npz")
    D = M.Data.__new__(M.Data)
    for k in ("nb", "unseen", "region", "static"):
        setattr(D, k, b[k])
    for k in M.PACK + ("init", "split"):
        if k != "static":
            setattr(D, k, np.concatenate([a[k], b[k]]))
    return D


if __name__ == "__main__":
    D = M.Data()
    keep = D.split != "test"
    np.savez_compressed(f"{HERE}/data/trainval_inputs.npz", split=D.split[keep], init=D.init[keep],
                        **{k: getattr(D, k)[keep] for k in M.PACK if k != "static"})
    del D
    E = load()
    print("packed; samples", len(E.index("train", seen_only=True)), len(E.index("val")), len(E.index("test")))
