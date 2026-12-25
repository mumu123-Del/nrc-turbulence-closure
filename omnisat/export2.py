"""Turn results into the web app's data files.   python export2.py WEB_DIR   (after model.py, model2.py, dsd_model.py)"""
import datetime as dt
import json
import os
import sys

import numpy as np
import torch

from build import LAT, CloudNet, cos_zenith, load_sat
from common import DATA, stations
from model import crps

HERE = os.path.dirname(os.path.abspath(__file__))


def rnd(a, n=2):
    return [None if not np.isfinite(v) else round(float(v), n) for v in a]


def cloud_field(nets, x, cz, s):
    bt = np.where(np.isfinite(x[:, [7, 9, 10, 12, 14, 15]]), x[:, [7, 9, 10, 12, 14, 15]], 290.0)
    b13 = bt[:, 3]
    ch = [(b13 - 260) / 30] + [(bt[:, i] - b13) / 10 for i in (0, 1, 2, 4, 5)]
    ch += [np.full_like(b13, cz), np.full_like(b13, LAT[s] / 45)]
    f = torch.from_numpy(np.stack(ch, 1).astype(np.float32))
    h = 0
    with torch.no_grad():
        for n in nets:
            q, logit = n(f)
            h = h + q[:, 1] * (torch.sigmoid(logit) > 0.5) / len(nets)
    return np.clip(h[0].numpy(), 0, 18)


def main(web):
    ST = stations()
    os.makedirs(f"{web}/data", exist_ok=True)
    os.makedirs(f"{web}/public/data", exist_ok=True)
    p = np.load(f"{HERE}/results/test_predictions2.npz")
    rows, per = [], {}
    for track in ("known", "unseen"):
        s, y = p[f"{track}_station"], p[f"{track}_y"]
        w, v, o = p[f"{track}_wn3"], p[f"{track}_v1"], p[f"{track}_omni2"]
        cw, co = crps(w, y), crps(o, y)
        for k in np.unique(s):
            per[int(k)] = (round(float(cw[s == k].mean()), 4), round(float(co[s == k].mean()), 4))
        rows += [[int(s[j]), int(p[f"{track}_init"][j]), int(p[f"{track}_lead"][j]), round(float(y[j]), 2),
                  rnd(w[j]), rnd(v[j]), rnd(o[j])] for j in range(len(y))]
    meta = [dict(idx=i, code=x["id"], name=x["name"], region=x["region"], unseen=bool(x["unseen"]), lat=x["lat"],
                 lon=x["lon"], crpsWn3=per.get(i, (None, None))[0], crpsOmni=per.get(i, (None, None))[1])
            for i, x in enumerate(ST)]
    json.dump(meta, open(f"{web}/data/stations.json", "w"), separators=(",", ":"))
    json.dump(rows, open(f"{web}/data/forecasts.json", "w"), separators=(",", ":"))
    r1 = json.load(open(f"{HERE}/results/results.json"))
    r1.pop("history", None)
    out = {"r1": r1, "r2": json.load(open(f"{HERE}/results/results2.json")),
           "dsd": json.load(open(f"{HERE}/results/dsd.json")) if os.path.exists(f"{HERE}/results/dsd.json") else None}
    json.dump(out, open(f"{web}/data/results.json", "w"), separators=(",", ":"))

    # satellite scenes: the two deepest-cloud station/time pairs of the test period per region, both frames
    nets = []
    for k in range(3):
        n = CloudNet("M")
        n.load_state_dict(torch.load(f"{HERE}/../satfusion/learn/weights/M_{k}.pt"))
        nets.append(n.eval())
    d = np.load(f"{DATA}/ds.npz")
    c, inits_, split = d["c3d"][:, :, 0, 1], d["init"], d["split"]
    cz = cos_zenith()
    scenes = []
    for region in ("us", "asia"):
        sm = np.array([x["region"] == region for x in ST])
        score = np.where((split == "test")[:, None] & sm[None], np.nan_to_num(c, nan=-1), -1)
        used_t, used_s = set(), set()
        for f in np.argsort(score, axis=None)[::-1]:
            if len(used_t) == 2:
                break
            i, s = (int(v) for v in np.unravel_index(f, score.shape))
            if i in used_t or s in used_s:
                continue
            frames = []
            for back in (3600, 0):
                x = load_sat(int(inits_[i]) - back)[s:s + 1]
                if not np.isfinite(x[0, 12]).all():
                    break
                t = dt.datetime.fromtimestamp(int(inits_[i]) - back, dt.timezone.utc)
                frames.append(dict(label=t.strftime("%m-%d %H UTC"), bands=[[rnd(row, 3) for row in x[0, b]] for b in range(16)],
                                   height=[rnd(row) for row in cloud_field(nets, x, cz[s], s)]))
            if len(frames) == 2:
                used_t.add(i)
                used_s.add(s)
                scenes.append(dict(id=ST[s]["id"], name=ST[s]["name"], region=region, frames=frames))
    json.dump(scenes, open(f"{web}/public/data/scenes.json", "w"), separators=(",", ":"))
    print("rows", len(rows), "scenes", len(scenes))


if __name__ == "__main__":
    main(sys.argv[1])
