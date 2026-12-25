"""Inference only: rebuild held-out test scenes from public data, run the committed weights and
compare with learn/results/pacific.json.   python -m learn.verify [case indices...]"""
import json
import sys

import numpy as np
import torch

from learn.cases import TEST
from learn.data import labelled_scene
from learn.evaluate import models, predict, lut_apply, RES
from learn.model import HERE, B13


def main(indices):
    lut = np.array(json.load(open(f"{HERE}/weights/lut.json")))
    ms = models()
    ref = {c["time"]: c for c in json.load(open(f"{RES}/pacific.json"))["cases"]}
    worst = 0.0
    for i in indices:
        t, band = TEST[i]
        s = labelled_scene(t, band)
        m = np.isfinite(s["h"])
        truth = s["h"][m].astype(np.float32)
        got = {"M": predict(ms["M"], s)[0][1][m], "LUT": lut_apply(lut, s["x"][B13][m] / 100)}
        for k, v in got.items():
            mae = float(np.abs(v - truth).mean())
            diff = abs(mae - ref[t.isoformat()][k]["mae"])
            worst = max(worst, diff)
            print(f"{t:%Y-%m-%d %H:%M} {k}: mae {mae:.4f} km  committed {ref[t.isoformat()][k]['mae']:.4f}  diff {diff:.4f}")
    print("PASS" if worst < 0.02 else "FAIL", f"largest difference {worst:.4f} km")
    sys.exit(0 if worst < 0.02 else 1)


if __name__ == "__main__":
    main([int(a) for a in sys.argv[1:]] or [4])
