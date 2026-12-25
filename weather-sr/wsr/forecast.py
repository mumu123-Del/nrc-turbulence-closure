"""Calibrate one real WeatherNext 2 forecast with the released weights.

    # once, after training: save per-pixel tables and blend weights (needs /tmp/fgn)
    python -m wsr.forecast release --fgn /tmp/fgn --wsr /tmp/wsr-data
    # any 2022 initial time: download 8 members, calibrate, write an npz
    python -m wsr.forecast run --date 2022-11-03T00 --lead 72 --region europe --wsr /tmp/wsr-data
"""
import argparse
from datetime import datetime

import numpy as np
import torch

from .calibrate import Calibrator, Data, Hybrid, PixelCalibration, apply
from .data import REGIONS, VARS, region_index
from .fgn import FGN, LEADS, MEMBER_IDS, coordinate, partial_chunk


def load_neural(truth):
    ck = torch.load(f"weights/neural_all_{truth}.pt", weights_only=False)
    model = Calibrator()
    model.load_state_dict(ck["model"])
    return model.eval(), ck["stats"]


def release(a):
    for truth in ("t0", "era5"):
        model, st = load_neural(truth)
        for region in REGIONS:
            data = Data(a.fgn, a.wsr, region, truth)
            pixel = PixelCalibration(data)
            hybrid = Hybrid(data, pixel, lambda d, n, k: apply(model, d, n, k, st))
            np.savez_compressed(f"weights/pixel_{region}_{truth}.npz",
                                bias=pixel.bias.numpy().astype(np.float16), alpha=pixel.alpha.numpy(),
                                factor=pixel.factor.numpy(), blend=hybrid.q.numpy())
            print("saved", region, truth, flush=True)


class OneForecast:
    """Minimal stand-in for calibrate.Data holding a single downloaded forecast."""

    def __init__(self, a):
        from .calibrate import steps_before_2022
        from . import ops
        step = int((datetime.fromisoformat(a.date) - datetime(2022, 1, 1)).total_seconds() // 3600 // 6)
        s = np.load(f"{a.wsr}/static_{a.region}.npz")
        self.lat, self.lon = s["lat"], s["lon"]
        self.static = ops.static_features(s["z"], s["lsm"], self.lat, ops.area_weights(self.lat))
        self.valid = steps_before_2022(1959) + step + a.lead // 6
        rows, cols = region_index(coordinate(FGN, "lat"), coordinate(FGN, "lon"), a.region)
        row0, row1 = rows.min(), rows.max() + 1
        fields = [partial_chunk(f"{FGN}/{v}/{step}.0.{a.lead // 6 - 1}.0.0", MEMBER_IDS, row0, row1)
                  [:, rows - row0][:, :, cols] for v in VARS]
        self.x = torch.from_numpy(np.stack(fields, 1))

    def members(self, n, k, rows=slice(None), cols=slice(None)):
        return self.x[..., rows, cols]

    def time(self, n, k):
        return self.valid


def run(a):
    data = OneForecast(a)
    k = LEADS.index(a.lead)
    model, st = load_neural(a.truth)
    table = np.load(f"weights/pixel_{a.region}_{a.truth}.npz")
    with torch.no_grad():
        neural = apply(model, data, 0, k, st)
    x = data.x
    mu = x.mean(0, keepdim=True)
    bias = torch.from_numpy(table["bias"][k].astype(np.float32))
    alpha, factor, q = (torch.from_numpy(table[key][k])[:, None, None] for key in ("alpha", "factor", "blend"))
    pixel = mu - alpha * bias + factor * (x - mu)
    out = (1 - q) * pixel + q * neural
    np.savez_compressed(a.out, members=out.numpy(), raw=x.numpy(), variables=VARS, lat=data.lat, lon=data.lon)
    print("wrote", a.out, "members", tuple(out.shape))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("command", choices=["release", "run"])
    p.add_argument("--fgn", default="/tmp/fgn")
    p.add_argument("--wsr", default="/tmp/wsr-data")
    p.add_argument("--date", default="2022-11-03T00")
    p.add_argument("--lead", type=int, default=72, choices=LEADS)
    p.add_argument("--region", default="eastasia", choices=list(REGIONS))
    p.add_argument("--truth", default="t0", choices=["t0", "era5"])
    p.add_argument("--out", default="calibrated.npz")
    a = p.parse_args()
    (release if a.command == "release" else run)(a)


if __name__ == "__main__":
    main()
