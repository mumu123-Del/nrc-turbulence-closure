"""Export round-2 reports and one real-forecast case per region for the dashboard.

    python -m wsr.export_fgn --fgn /tmp/fgn --wsr /tmp/wsr-data --results results --app ..
"""
import argparse
import json
import os
import shutil

import numpy as np
import torch

from . import common, ops
from .calibrate import Data
from .data import REGIONS, VARS, timestamp
from .evaluate import load_model

PANELS = ["coarse", "bicubic", "ours", "native", "truth"]


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fgn", default="/tmp/fgn")
    p.add_argument("--wsr", default="/tmp/wsr-data")
    p.add_argument("--results", default="results")
    p.add_argument("--app", default="..")
    p.add_argument("--case", type=int, default=30, help="test field index (lead 24 h when divisible by 3)")
    a = p.parse_args()
    torch.manual_seed(7)
    os.makedirs(f"{a.app}/public/fgn", exist_ok=True)
    for f in ["fgn_t0.json", "fgn_era5.json", "chain.json", "advanced.json"]:
        shutil.copy(f"{a.results}/{f}", f"{a.app}/src/data/{f}")

    model, st = load_model("weights/ensemble_transfer.pt")
    model.smooth = True
    meta = {"height": 192, "width": 288, "variables": VARS, "panels": PANELS, "cases": {}}
    for region in REGIONS:
        d = Data(a.fgn, a.wsr, region, "era5")
        n, k = d.split["test"][a.case]
        native = d.members(n, k)[:1]
        with torch.no_grad():
            c = common.normalise(ops.coarsen(native, d.w), st)
            base = ops.smooth_up(c)
            tf = ops.time_features([d.time(n, k)], d.lon).expand(-1, -1, base.shape[-2], -1)
            ours = model(c, base, d.static[None], tf, torch.zeros_like(base), d.w[None, None],
                         st["res_std"]) * st["std"] + st["mean"]
        fields = {
            "coarse": ops.coarsen(native, d.w).repeat_interleave(6, 2).repeat_interleave(6, 3),
            "bicubic": base * st["std"] + st["mean"],
            "ours": ours,
            "native": native,
            "truth": d.truth(n, k)[None],
        }
        blob, ranges = [], []
        for v in range(4):
            lo, hi = np.percentile(fields["truth"][0, v].numpy(), [0.5, 99.5])
            ranges.append([float(lo), float(hi)])
            for panel in PANELS:
                x = fields[panel][0, v].numpy()
                blob.append(np.clip((x - lo) / (hi - lo) * 255, 0, 255).round().astype(np.uint8))
        np.stack(blob).tofile(f"{a.app}/public/fgn/{region}.bin")
        label = f"{timestamp(d.time(n, k))}（提前 24 小时预报）" if k == 0 else str(timestamp(d.time(n, k)))
        meta["cases"][region] = {"time": label, "ranges": ranges}
    json.dump(meta, open(f"{a.app}/public/fgn/meta.json", "w"), ensure_ascii=False)


if __name__ == "__main__":
    main()
