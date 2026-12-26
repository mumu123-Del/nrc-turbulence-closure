"""POST-HOC bug fix, not part of the preregistered headline.

model2.adapt() for held-out stations received only held-out predictions, so their seen neighbours had no errors and
the correction was silently zero.  Here the neighbours' errors come from the seen-track predictions, with the same
(tau, kappa, alpha) already chosen on validation.   python posthoc_unseen.py
"""
import json
import os

import numpy as np

import model as M
import model2 as M2
from common import LEADS

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    d = np.load(f"{HERE}/results/test_inputs.npz")
    D = M.Data.__new__(M.Data)
    for k in ("y", "wn", "init", "split", "unseen"):
        setattr(D, k, d[k])
    p = np.load(f"{HERE}/results/test_predictions2.npz")
    params = json.load(open(f"{HERE}/results/results2.json"))["correction"]
    nb = M2.neighbours(D)[0]
    known = D.index("test", seen_only=True)
    unseen = D.index("test", unseen_only=True)
    both = np.concatenate([known, unseen])
    q = np.concatenate([p["known_blend"], p["unseen_blend"]])
    # held-out rows of the error table are never read: only seen neighbours are averaged
    assert not D.unseen[nb].any()
    fixed = M2.adapt(D, nb, both, q, False, *params)[len(known):]
    y = D.y[unseen[:, 0], unseen[:, 1], unseen[:, 2]]
    assert np.allclose(y, p["unseen_y"])
    c = {"fixed": M.crps(fixed, y), "omni2": M.crps(p["unseen_omni2"], y), "wn3": M.crps(p["unseen_wn3"], y)}
    out = {"label": "post-hoc", "n": int(len(y)), **{f"crps_{k}": float(v.mean()) for k, v in c.items()},
           "fixed_minus_omni2_ci": M.boot(c["fixed"] - c["omni2"], unseen[:, 0]),
           "fixed_minus_wn3_ci": M.boot(c["fixed"] - c["wn3"], unseen[:, 0]),
           "by_lead": {str(L): float(c["fixed"][unseen[:, 2] == i].mean()) for i, L in enumerate(LEADS)}}
    json.dump(out, open(f"{HERE}/results/posthoc_unseen.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
