"""Learned corrections to physical transport.

    python -m learn.evolve cloud     H11: optical-flow extrapolation + residual CNN (East Asia, B13)
    python -m learn.evolve aerosol   H12: wind advection + residual CNN (GEFS-Aerosols fine-mode AOD)
"""
import datetime as dt
import json
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

os.environ.setdefault("SATFUSION_CACHE", f"/tmp/sfcache_{sys.argv[1] if len(sys.argv) > 1 else 'x'}")
from learn.cases import *                          # noqa: E402,F403
from learn.model import OUT, HERE                  # noqa: E402

RES = f"{HERE}/results"


class Res(nn.Module):
    """Small dilated CNN whose output (initialised at zero) is added to the physical forecast."""
    def __init__(self, cin, c=24):
        super().__init__()
        layers = [nn.Conv2d(cin, c, 3, padding=1), nn.GELU()]
        for d in (2, 4, 8, 1):
            layers += [nn.Conv2d(c, c, 3, padding=d, dilation=d, padding_mode="replicate"), nn.GELU()]
        layers.append(nn.Conv2d(c, 1, 1))
        nn.init.zeros_(layers[-1].weight)
        nn.init.zeros_(layers[-1].bias)
        self.net = nn.Sequential(*layers)

    def forward(self, x):
        return x[:, :1] + self.net(x)


def fit(sample, cin, steps, seed=0, lr=3e-3):
    torch.manual_seed(seed)
    net = Res(cin)
    opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=0.05)
    sch = torch.optim.lr_scheduler.OneCycleLR(opt, lr, total_steps=steps, pct_start=0.1)
    for it in range(steps):
        x, y = sample()
        loss = F.mse_loss(net(x), y)
        opt.zero_grad()
        loss.backward()
        opt.step()
        sch.step()
        if it % 300 == 0:
            print("step", it, round(loss.item(), 5), flush=True)
    return net.eval()


# ---------------------------------------------------------------- cloud evolution
def cloud_case(t):
    from satfusion_pipeline.nowcast import flow, advect
    from learn.data import native
    path = f"{OUT}/now/{t:%m%d%H%M}.npz"
    if os.path.exists(path):
        return dict(np.load(path))

    def b13(m):
        x = native(t + dt.timedelta(minutes=m), EASIA, (13,))[0][0]
        h, w = x.shape[0] // 2 * 2, x.shape[1] // 2 * 2
        return x[:h, :w].reshape(h // 2, 2, w // 2, 2).mean((1, 3)).astype(np.float32)    # 4 km

    prev, now = b13(-10), b13(0)
    u, v = flow(prev, now)
    out = dict(now=now)
    prev_on = np.nan_to_num(advect(prev, u, v, 1), nan=280)
    for lead in (30, 60):
        n = lead // 10
        out[f"truth{lead}"] = b13(lead)
        out[f"adv{lead}"] = advect(now, u, v, n).astype(np.float32)
        out[f"tend{lead}"] = advect(np.nan_to_num(now, nan=280) - prev_on, u, v, n).astype(np.float32)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **out)
    shutil.rmtree(os.environ["SATFUSION_CACHE"], ignore_errors=True)
    return out


def cloud_tensor(c, lead):
    f = lambda a: np.nan_to_num((a - 260) / 30, nan=0.0)
    adv = f(c[f"adv{lead}"])
    x = np.stack([adv, f(c["now"]) - adv, np.nan_to_num(c[f"tend{lead}"] / 10)])
    y = f(c[f"truth{lead}"])[None]
    return x.astype(np.float32), y.astype(np.float32)


def cloud():
    torch.set_num_threads(1)
    train, test = [], []
    for out, times in ((train, NOW_TRAIN), (test, NOW_TEST)):
        for t in times:
            try:
                out.append((t, cloud_case(t)))
                print("case", t, flush=True)
            except Exception as e:
                print("FAILED", t, repr(e), flush=True)
    res, preds = {}, {}
    for lead in (30, 60):
        data = [cloud_tensor(c, lead) for _, c in train]
        rng = np.random.default_rng(lead)

        def sample():
            xs, ys = [], []
            for _ in range(8):
                x, y = data[rng.integers(len(data))]
                r, c = rng.integers(20, x.shape[1] - 84), rng.integers(20, x.shape[2] - 84)
                xs.append(x[:, r:r + 64, c:c + 64])
                ys.append(y[:, r:r + 64, c:c + 64])
            return torch.from_numpy(np.stack(xs)), torch.from_numpy(np.stack(ys))

        net = fit(sample, 3, 1800)
        torch.save(net.state_dict(), f"{HERE}/weights/evolve{lead}.pt")
        rows = []
        for t, c in test:
            x, _ = cloud_tensor(c, lead)
            with torch.no_grad():
                p = net(torch.from_numpy(x)[None])[0, 0].numpy() * 30 + 260
            truth, adv, now = c[f"truth{lead}"], c[f"adv{lead}"], c["now"]
            m = np.zeros(truth.shape, bool)
            m[20:-20, 20:-20] = True
            m &= np.isfinite(truth) & np.isfinite(adv) & np.isfinite(now)
            r = lambda a: float(np.sqrt(np.mean((a[m] - truth[m]) ** 2)))
            rows.append(dict(time=t.isoformat(), learned=r(p), flow=r(adv), persistence=r(now)))
            print(lead, json.dumps(rows[-1]), flush=True)
        res[str(lead)] = dict(cases=rows, wins=sum(a["learned"] < a["flow"] for a in rows), n=len(rows))
    res["H11"] = bool(all(res[k]["wins"] >= 5 for k in ("30", "60")))
    json.dump(res, open(f"{RES}/evolve.json", "w"), indent=1)
    print("H11", res["H11"])


# ---------------------------------------------------------------- fine-mode aerosol
def aero_case(day):
    from satfusion_pipeline import gefs
    path = f"{OUT}/aero/{day:%Y%m%d}.npz"
    if os.path.exists(path):
        return dict(np.load(path))
    t0 = dt.datetime(day.year, day.month, day.day)
    fine = lambda s: ":AOTK:" in s and ">=5.45e-07,<=5.65e-07" in s and any(
        k in s for k in ("Sulphate", "organic matter", "Black carbon"))
    g = []
    for t in (t0, t0 + dt.timedelta(hours=12)):
        recs = gefs.records(gefs.url("aod", t, 0), fine)
        assert len(recs) == 3, len(recs)
        g.append((recs[0][1], recs[0][2], sum(r[3] for r in recs)))
    w = [gefs.records(gefs.url("atmos", t0, fh), lambda x: ":UGRD:850 mb:" in x or ":VGRD:850 mb:" in x)
         for fh in range(0, 13, 3)]
    out = {}
    for name, box in gefs.REGIONS.items():
        now, truth = (gefs.crop(*x, box, 0.5) for x in g)
        uv = [[gefs.crop(*r[1:], box, 0.5) for r in sorted(a, key=lambda r: ":VGRD:" in r[0])] for a in w]
        adv = gefs.advect(box, now, [a[0] for a in uv], [a[1] for a in uv], 12)
        um, vm = np.mean([a[0] for a in uv], 0), np.mean([a[1] for a in uv], 0)
        out[name] = np.stack([adv, now - adv, um / 15, vm / 15, truth]).astype(np.float32)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, **out)
    return out


def aerosol():
    torch.set_num_threads(1)

    def get(d):
        try:
            return d, aero_case(d)
        except Exception as e:
            print("FAILED", d, repr(e), flush=True)
            return d, None

    with ThreadPoolExecutor(3) as ex:
        train = [c for c in ex.map(get, AERO_TRAIN) if c[1]]
        test = [c for c in ex.map(get, AERO_TEST) if c[1]]
    print("aerosol cases", len(train), len(test), flush=True)

    def tensor(a):
        x = a[:4].copy()
        x[:2] *= 4
        return torch.from_numpy(x), torch.from_numpy(a[4:] * 4)

    data = [tensor(a) for _, c in train for a in c.values()]
    nets = []
    for seed in range(3):
        rng = np.random.default_rng(seed)

        def sample():
            x, y = data[rng.integers(len(data))]
            r, c = rng.integers(0, x.shape[1] - 32), rng.integers(0, x.shape[2] - 40)
            return x[None, :, r:r + 32, c:c + 40], y[None, :, r:r + 32, c:c + 40]

        nets.append(fit(sample, 4, 2000, seed))
        torch.save(nets[-1].state_dict(), f"{HERE}/weights/aerosol_{seed}.pt")
    rows, maps = [], {}
    for d, c in test:
        for name, a in c.items():
            x, _ = tensor(a)
            with torch.no_grad():
                p = sum(n(x[None])[0, 0] for n in nets).numpy() / 3 / 4
            adv, now, truth = a[0], a[0] + a[1], a[4]
            r = lambda z: float(np.sqrt(np.mean((z - truth)[4:-4, 4:-4] ** 2)))
            rows.append(dict(region=name, date=str(d), learned=r(p), advect=r(adv), persistence=r(now)))
            maps[name] = dict(date=str(d), shape=list(truth.shape),
                              **{k: np.round(v, 3).ravel().tolist() for k, v in
                                 dict(now=now, advect=adv, learned=p, truth=truth).items()})
    wins = sum(a["learned"] < a["advect"] for a in rows)
    pooled = {k: float(np.mean([a[k] for a in rows])) for k in ("learned", "advect", "persistence")}
    res = dict(cases=rows, wins=wins, n=len(rows), mean_rmse=pooled, H12=bool(wins >= 0.8 * len(rows)))
    json.dump(res, open(f"{RES}/aerosol.json", "w"), indent=1)
    json.dump(maps, open(f"{RES}/aerosol_maps.json", "w"))
    print({k: res[k] for k in ("wins", "n", "mean_rmse", "H12")})


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    os.makedirs(f"{HERE}/weights", exist_ok=True)
    {"cloud": cloud, "aerosol": aerosol}[sys.argv[1]]()
