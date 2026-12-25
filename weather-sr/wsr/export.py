"""Export the evaluation report and a few test cases for the web dashboard.

    python -m wsr.export --data /tmp/wsr-data --runs runs --results results --app ..
"""
import argparse
import json
import os
import shutil

import numpy as np
import torch

from . import common, ops
from .data import VARS, timestamp
from .evaluate import load_model

PANELS = ["input", "bicubic", "model", "truth"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="data")
    p.add_argument("--runs", default="runs")
    p.add_argument("--results", default="results")
    p.add_argument("--app", default="..")
    p.add_argument("--time", type=int, default=121, help="test sample index")
    a = p.parse_args()
    torch.manual_seed(7)
    os.makedirs(f"{a.app}/public/cases", exist_ok=True)
    os.makedirs(f"{a.app}/src/data", exist_ok=True)
    for f in ["metrics.json", "dressing.json"]:
        shutil.copy(f"{a.results}/{f}", f"{a.app}/src/data/{f}")
    model, st = load_model(f"{a.runs}/ensemble_transfer/model.pt")
    meta = {"height": 192, "width": 288, "variables": VARS, "panels": PANELS, "cases": {}}
    for name in ["eastasia", "europe", "namerica"]:
        reg = common.Region(a.data, "test", name)
        idx = np.array([a.time])
        with torch.no_grad():
            inputs, _ = common.full_batch(reg, st, idx)
            truth = reg.physical(idx)
            fields = {
                "input": ops.coarsen(truth, reg.w).repeat_interleave(6, 2).repeat_interleave(6, 3),
                "bicubic": inputs[1] * st["std"] + st["mean"],
                "model": model(*inputs, st["res_std"]) * st["std"] + st["mean"],
                "truth": truth,
            }
        blob, ranges = [], []
        for v in range(4):
            lo, hi = np.percentile(truth[0, v].numpy(), [0.5, 99.5])
            ranges.append([float(lo), float(hi)])
            for panel in PANELS:
                x = fields[panel][0, v].numpy()
                blob.append(np.clip((x - lo) / (hi - lo) * 255, 0, 255).round().astype(np.uint8))
        np.stack(blob).tofile(f"{a.app}/public/cases/{name}.bin")
        meta["cases"][name] = {"time": str(timestamp(reg.times[a.time])), "ranges": ranges}
    json.dump(meta, open(f"{a.app}/public/cases/meta.json", "w"))


if __name__ == "__main__":
    main()
