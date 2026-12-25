"""Round-2 ablations on the 2020-2021 ERA5 test set.

    python -m wsr.advanced --data /tmp/wsr-data --runs /tmp/runs --out results

  ours_block   ensemble_transfer with the original block-constant exact step
  ours_sec     the same weights and noise with Smooth Exact Conservation
  fgn_style    same size/data/steps trained with the FGN recipe: conditional
               noise + pointwise CRPS, no conservation, no terrain head
"""
import argparse
import json
import os

import numpy as np
import torch

from . import common, ops
from .calibrate import bootstrap
from .data import REGIONS, VARS
from .evaluate import MEMBERS, Score, load_model


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--data", default="/tmp/wsr-data")
    p.add_argument("--runs", default="/tmp/runs")
    p.add_argument("--out", default="results")
    p.add_argument("--stride", type=int, default=3, help="use every n-th test time")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    torch.set_num_threads(a.threads)

    block, st = load_model("weights/ensemble_transfer.pt")
    sec, _ = load_model("weights/ensemble_transfer.pt")
    sec.smooth = True
    models = {"ours_block": (block, st), "ours_sec": (sec, st)}
    path = "weights/fgn_style.pt" if os.path.exists("weights/fgn_style.pt") else f"{a.runs}/fgn_style/model.pt"
    models["fgn_style"] = load_model(path)

    result = {"variables": VARS, "regions": {}}
    for name in REGIONS:
        region = common.Region(a.data, "test", name)
        idx = range(0, len(region.raw), a.stride)
        scores = {m: Score(region.w) for m in models}
        jumps = {m: [] for m in [*models, "truth"]}
        with torch.no_grad():
            for t in idx:
                inputs, y = common.full_batch(region, st, np.array([t]))
                truth = region.physical(np.array([t]))
                coarse = ops.coarsen(truth, region.w)
                jumps["truth"].append(ops.edge_jump_ratio(truth[0]))
                for m, (model, s) in models.items():
                    torch.manual_seed(int(t))
                    out = []
                    for _ in range(MEMBERS // 4):
                        inp = [x.expand(4, *x.shape[1:]) for x in inputs]
                        out.append(model(*inp, s["res_std"]))
                    members = torch.cat(out) * s["std"] + s["mean"]
                    scores[m].add(members, truth, coarse, region.w)
                    jumps[m].append(ops.edge_jump_ratio(members.std(0)))
        entry = {m: s.summary() for m, s in scores.items()}
        for m in jumps:
            entry.setdefault(m, {})["edge_jump_ratio"] = torch.stack(jumps[m]).mean(0).tolist()

        def per_time(m):
            return torch.stack(scores[m].crps).numpy()[:, None, :]

        entry["_vs"] = {"sec_vs_block": bootstrap(per_time("ours_sec"), per_time("ours_block"), block=4),
                        "ours_vs_fgn_style": bootstrap(per_time("ours_sec"), per_time("fgn_style"), block=4)}
        result["regions"][name] = entry
        result["test_times"] = len(idx)
        print(name, {k: np.round(v["change"], 3).tolist() for k, v in entry["_vs"].items()}, flush=True)
    json.dump(result, open(f"{a.out}/advanced.json", "w"), indent=1)


if __name__ == "__main__":
    main()
