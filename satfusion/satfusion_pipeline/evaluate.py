"""Run the preregistered stereo (H1-H3) and nowcast (H4) tests.

    python -m satfusion_pipeline.evaluate dev
    python -m satfusion_pipeline.evaluate test
"""
import datetime as dt
import json
import sys

import numpy as np
from scipy.ndimage import binary_erosion

from . import geo
from .nowcast import flow, advect
from .stereo import PARAMS, grid, stereo

T = lambda s: dt.datetime.strptime(s, "%Y-%m-%d %H:%M")
TROP = ((-25.0, 5.0), (170.0, 190.0))
NPAC = ((20.0, 45.0), (170.0, 190.0))
CASES = {
    "dev": [("dev", TROP, "2026-12-01 00:00")],
    "test": [("A1", TROP, "2026-12-05 00:00"), ("A2", TROP, "2026-12-10 06:00"),
             ("A3", TROP, "2026-12-15 12:00"), ("A4", TROP, "2026-12-20 18:00"),
             ("B1", NPAC, "2026-12-08 00:00"), ("B2", NPAC, "2026-12-18 12:00")],
}


def scene(box, time, params=PARAMS):
    lat, lon = grid(*box, params["res"])
    h9 = geo.himawari(time, 13, *box)
    g18 = geo.goes(time, *box)
    height, ncc, valid = stereo(h9, g18, lat, lon, params)
    bt = h9.sample(lat, lon, 0.0)
    # official products are on the GOES fixed grid without parallax correction, so look them up at
    # the pixel where GOES sees a point at the stereo height
    acha = geo.goes(time, *box, product="ABI-L2-ACHA2KMF", var="HT").sample(lat, lon, height, order=0) / 1000.0
    bcm = geo.goes(time, *box, product="ABI-L2-ACMF", var="BCM").sample(lat, lon, height, order=0)
    bt_at_h = h9.sample(lat, lon, height)
    return dict(lat=lat, lon=lon, height=height, ncc=ncc, valid=valid, bt=bt, bt_at_h=bt_at_h,
                acha=acha, bcm=bcm, h9=h9, g18=g18)


def score(s):
    v = s["valid"]
    clear = v & (s["bcm"] == 0) & binary_erosion(s["bcm"] == 0, iterations=3)
    cloudy = v & (s["bcm"] == 1) & np.isfinite(s["acha"]) & np.isfinite(s["bt_at_h"])
    out = dict(valid_fraction=float(v.mean()), n_clear=int(clear.sum()), n_cloudy=int(cloudy.sum()))
    out["clear_median_abs_km"] = float(np.median(np.abs(s["height"][clear]))) if clear.any() else None
    if cloudy.any():
        h, ref = s["height"][cloudy], s["acha"][cloudy]
        naive = np.clip((300.0 - s["bt_at_h"][cloudy]) / 6.5, 0, None)
        out.update(stereo_vs_acha_medae_km=float(np.median(np.abs(h - ref))),
                   naive_vs_acha_medae_km=float(np.median(np.abs(naive - ref))),
                   stereo_minus_acha_median_km=float(np.median(h - ref)),
                   corr_stereo_acha=float(np.corrcoef(h, ref)[0, 1]))
    out["H1"] = None if out["n_clear"] < 200 else out["clear_median_abs_km"] <= 1.0
    out["H2"] = bool(cloudy.any() and out["stereo_vs_acha_medae_km"] <= 1.5)
    out["H3"] = bool(cloudy.any() and out["stereo_vs_acha_medae_km"] < out["naive_vs_acha_medae_km"])
    return out


def nowcast_score(box, time):
    lat, lon = grid(*box, 0.04)
    f = lambda m: geo.himawari(time + dt.timedelta(minutes=m), 13, *box).sample(lat, lon)
    prev, now = f(-10), f(0)
    u, v = flow(prev, now)
    out = {}
    for lead in (30, 60):
        truth = f(lead)
        pred = advect(now, u, v, lead / 10)
        # common mask away from the inflow boundary
        m = np.zeros(lat.shape, bool)
        m[40:-40, 40:-40] = True
        m &= np.isfinite(truth) & np.isfinite(pred) & np.isfinite(now)
        r = lambda x: float(np.sqrt(np.mean((x[m] - truth[m]) ** 2)))
        out[str(lead)] = dict(rmse_flow=r(pred), rmse_persistence=r(now))
    out["H4"] = all(out[k]["rmse_flow"] < out[k]["rmse_persistence"] for k in ("30", "60"))
    return out


def main(which):
    results = {}
    for name, box, t in CASES[which]:
        s = scene(box, T(t))
        results[name] = dict(time=t, box=box, stereo=score(s), nowcast=nowcast_score(box, T(t)))
        print(name, json.dumps(results[name]["stereo"]), json.dumps(results[name]["nowcast"]), flush=True)
    json.dump(dict(params=PARAMS, cases=results), open(f"satfusion_results/stereo_{which}.json", "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1])
