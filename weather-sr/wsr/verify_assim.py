"""Inference-only verification: reload the committed weights, rescore the unseen test
stations and compare with results/assim_main.json.  Safe for a validation machine.

    python -m wsr.verify_assim --data /tmp/st/stations.npz
"""
import argparse
import json
import platform
import sys

import numpy as np

from . import st_assim as sa
from . import st_model as sm
from .export_assim import load_models


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="/tmp/st/stations.npz")
    p.add_argument("--weights", default="weights/assim")
    p.add_argument("--results", default="results/assim_main.json")
    a = p.parse_args()
    D = sa.load(a.data, "main")
    te = D.samples("test", np.flatnonzero(D.unseen))
    y = sm.target_of(D, te)
    saved = json.load(open(a.results))["scores"]
    failed = False
    print("host", platform.node(), "samples", len(te))
    scores = {"geo": [], "da": []}
    for seed in range(len(saved["da"]["seed_crps"])):
        static, model = load_models(a.weights, seed)
        for name, x in (("geo", sm.predict(D, static, te)), ("da", sa.predict(D, model, te))):
            crps = float(sm.fair_crps(x, y).mean())
            stored = saved[name]["seed_crps"][seed]
            ok = abs(crps - stored) < 2e-3
            failed |= not ok
            print(f"{name} seed {seed}: recomputed {crps:.5f} stored {stored:.5f} {'OK' if ok else 'MISMATCH'}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
