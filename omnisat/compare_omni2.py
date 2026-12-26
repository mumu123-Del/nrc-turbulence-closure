"""EXPLORATORY (not preregistered): OMNI-3 vs the folk-branch OMNI-2 on identical (init, station, lead) samples.

    git show origin/folk:omnisat/results/test_predictions2.npz > /tmp/omni2.npz
    python compare_omni2.py /tmp/omni2.npz
"""
import json
import os
import sys

import numpy as np

import model as M

HERE = os.path.dirname(os.path.abspath(__file__))
a, b = np.load(f"{HERE}/results/omni3_predictions.npz"), np.load(sys.argv[1])
out = {}
for t in ("known", "unseen"):
    key = lambda z: list(zip(z[f"{t}_init"].tolist(), z[f"{t}_station"].tolist(),
                             (z[f"{t}_lead"].tolist())))
    ib = {k: n for n, k in enumerate(key(b))}
    pairs = [(n, ib[k]) for n, k in enumerate(key(a)) if k in ib]
    i, j = map(np.array, zip(*pairs))
    y = a[f"{t}_y"][i]
    assert np.allclose(y, b[f"{t}_y"][j]) and np.allclose(a[f"{t}_wn3"][i], b[f"{t}_wn3"][j], atol=1e-3)
    q = {"wn3": a[f"{t}_wn3"][i], "omni2": b[f"{t}_omni2"][j], "omni3": a[f"{t}_omni3"][i]}
    q["mean_2_3"] = (q["omni2"] + q["omni3"]) / 2
    c = {k: M.crps(v, y) for k, v in q.items()}
    g = a[f"{t}_init"][i]
    out[t] = dict(n=len(i), n_inits=len(set(g.tolist())), crps={k: round(float(v.mean()), 4) for k, v in c.items()},
                  diff_ci={f"{x}-{z}": [round(float((c[x] - c[z]).mean()), 4)] + [round(v, 4) for v in M.boot(c[x] - c[z], g)]
                           for x, z in (("omni3", "omni2"), ("mean_2_3", "omni3"), ("mean_2_3", "wn3"))})
    print(t, json.dumps(out[t]))
json.dump(out, open(f"{HERE}/results/compare_omni2.json", "w"), indent=1)
