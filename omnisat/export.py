"""Turn results into the web app's data files.   python export.py WEB_DIR"""
import datetime as dt
import json
import os
import sys

import numpy as np

from build import cloud3d, cos_zenith, load_sat, CloudNet
from common import DATA, stations
from model import crps

HERE = os.path.dirname(os.path.abspath(__file__))


def rnd(a, n=2):
    return [None if not np.isfinite(v) else round(float(v), n) for v in a]


def main(web):
    import torch
    ST = stations()
    os.makedirs(f"{web}/src/data", exist_ok=True)
    os.makedirs(f"{web}/public/data", exist_ok=True)
    p = np.load(f"{HERE}/results/test_predictions.npz")
    rows, per = [], {}
    for track in ("known", "unseen"):
        s, y = p[f"{track}_station"], p[f"{track}_y"]
        w, o = p[f"{track}_wn3"], p[f"{track}_full"]
        cw, co = crps(w, y), crps(o, y)
        for k in np.unique(s):
            per[int(k)] = (float(cw[s == k].mean()), float(co[s == k].mean()))
        rows += [[int(s[j]), int(p[f"{track}_init"][j]), int(p[f"{track}_lead"][j]), round(float(y[j]), 2),
                  rnd(w[j]), rnd(o[j])] for j in range(len(y))]
    meta = [dict(id=x["id"], idx=i, name=x["name"], region=x["region"], unseen=x["unseen"], lat=x["lat"], lon=x["lon"],
                 crpsWn3=per.get(i, (None, None))[0], crpsOmni=per.get(i, (None, None))[1]) for i, x in enumerate(ST)]
    json.dump(dict(stations=meta, rows=rows), open(f"{web}/src/data/forecasts.json", "w"), separators=(",", ":"))
    for name in ("results", "dsd"):
        r = json.load(open(f"{HERE}/results/{name}.json"))
        r.pop("history", None)
        json.dump(r, open(f"{web}/src/data/{name}.json", "w"))

    # satellite scenes: the four deepest-cloud station/time pairs of the test period, two per region
    torch.set_num_threads(4)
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
        used = set()
        for f in np.argsort(score, axis=None)[::-1]:
            i, s = np.unravel_index(f, score.shape)
            if i in used or len(used) == 2:
                continue
            used.add(int(i))
            x = load_sat(int(inits_[i]))[s:s + 1]
            if not np.isfinite(x[0, 12]).all():
                continue
            bt = np.where(np.isfinite(x[0]), x[0], -999)
            bands = [[rnd(row, 3) for row in bt[b]] for b in range(16)]
            h = cloud_field(nets, x, cz[s:s + 1], s)
            scenes.append(dict(id=ST[s]["id"], name=ST[s]["name"],
                               time=dt.datetime.fromtimestamp(int(inits_[i]), dt.timezone.utc).strftime("%m-%d %H UTC"),
                               bands=bands, height=[rnd(row) for row in h]))
    json.dump(scenes, open(f"{web}/public/data/scenes.json", "w"), separators=(",", ":"))
    print("rows", len(rows), "scenes", len(scenes))


def cloud_field(nets, x, cz, s):
    import torch
    from build import LAT
    bands = [7, 9, 10, 12, 14, 15]
    bt = np.where(np.isfinite(x[:, bands]), x[:, bands], 290.0)
    b13 = bt[:, 3]
    ch = [(b13 - 260) / 30] + [(bt[:, i] - b13) / 10 for i in (0, 1, 2, 4, 5)]
    ch += [np.full_like(b13, cz[0]), np.full_like(b13, LAT[s] / 45)]
    f = torch.from_numpy(np.stack(ch, 1).astype(np.float32))
    with torch.no_grad():
        h = sum((n(f)[0][:, 1] * (torch.sigmoid(n(f)[1]) > 0.5)) for n in nets) / len(nets)
    return np.clip(h[0].numpy(), 0, 18)


if __name__ == "__main__":
    main(sys.argv[1])
