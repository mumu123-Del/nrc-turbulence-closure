"""Run H7-H10 and H13.   python -m learn.evaluate pacific | viirs-fetch | viirs"""
import datetime as dt
import glob
import json
import os
import re
import shutil
import sys

import numpy as np
import torch

os.environ.setdefault("SATFUSION_CACHE", "/tmp/sfcache_eval")
from learn.model import Net, features, load, OUT, HERE, B13   # noqa: E402
from learn.cases import *                                     # noqa: E402,F403

RES = f"{HERE}/results"
BINS = np.arange(180, 311, 2.0)


def lut_fit():
    bt, h = [], []
    for p in sorted(glob.glob(f"{OUT}/train/*.npz")):
        s = load(p)
        m = np.isfinite(s["h"])
        bt.append(s["x"][B13][m] / 100)
        h.append(s["h"][m].astype(np.float32))
    bt, h = np.concatenate(bt), np.concatenate(h)
    k = np.digitize(bt, BINS)
    lut = np.full(len(BINS) + 1, np.nan)
    for i in range(len(lut)):
        if (k == i).sum() > 200:
            lut[i] = np.median(h[k == i])
    ok = np.isfinite(lut)
    return np.interp(np.arange(len(lut)), np.flatnonzero(ok), lut[ok])


def models():
    out = {}
    for name in ("M", "M1", "PIX"):
        nets = []
        for p in sorted(glob.glob(f"{HERE}/weights/{name}_*.pt")):
            n = Net(name)
            n.load_state_dict(torch.load(p, weights_only=True))
            nets.append(n.eval())
        out[name] = nets
    return out


@torch.no_grad()
def predict(nets, s):
    """Ensemble mean of quantiles (3,H,W) and cloud probability.

    Every tile has the same shape (edge-padded): the CPU convolution library caches per shape and
    otherwise grows without bound."""
    x = features(s)
    H, W = x.shape[1:]
    S, M = 384, 24
    x = np.pad(x, ((0, 0), (M, M + (-H) % S), (M, M + (-W) % S)), mode="edge")
    q, pc = np.zeros((3, H, W), np.float32), np.zeros((H, W), np.float32)
    for r in range(0, H, S):
        for c in range(0, W, S):
            t = torch.from_numpy(np.ascontiguousarray(x[:, r:r + S + 2 * M, c:c + S + 2 * M]))[None]
            h, w = min(S, H - r), min(S, W - c)
            for net in nets:
                a, b = net(t)
                q[:, r:r + h, c:c + w] += a[0, :, M:M + h, M:M + w].numpy() / len(nets)
                pc[r:r + h, c:c + w] += b[0, M:M + h, M:M + w].sigmoid().numpy() / len(nets)
    return q, pc


def lut_apply(lut, bt):
    return lut[np.digitize(bt, BINS)].astype(np.float32)


def pacific():
    torch.set_num_threads(4)
    lut, ms = lut_fit(), models()
    json.dump([round(float(v), 4) for v in lut], open(f"{HERE}/weights/lut.json", "w"))
    cases, pool = [], {}
    for p in sorted(glob.glob(f"{OUT}/test/*.npz")):
        i = int(os.path.basename(p)[:2])
        t, band = TEST[i]
        s = load(p)
        m = np.isfinite(s["h"])
        truth = s["h"][m].astype(np.float32)
        acha = s["acha"][m].astype(np.float32)
        preds = {"LUT": lut_apply(lut, s["x"][B13][m] / 100)}
        row = dict(time=t.isoformat(), band=band, n=int(m.sum()))
        for name, nets in ms.items():
            q, _ = predict(nets, s)
            preds[name] = q[1][m]
            if name == "M":
                row["coverage80"] = float(((truth >= q[0][m]) & (truth <= q[2][m])).mean())
        ok = np.isfinite(acha)
        for name, v in preds.items():
            row[name] = dict(mae=float(np.abs(v - truth).mean()), medae=float(np.median(np.abs(v - truth))),
                             mae_acha=float(np.abs(v[ok] - acha[ok]).mean()))
            pool.setdefault(name, []).append(np.abs(v - truth))
        row["stereo_mae_acha"] = float(np.abs(truth[ok] - acha[ok]).mean())
        cases.append(row)
        print(json.dumps(row), flush=True)
    pooled = {k: float(np.concatenate(v).mean()) for k, v in pool.items()}
    w7 = sum(c["M"]["mae"] < c["LUT"]["mae"] for c in cases)
    w8 = sum(c["M"]["mae"] < c["M1"]["mae"] for c in cases)
    cov = float(np.average([c["coverage80"] for c in cases], weights=[c["n"] for c in cases]))
    red = 1 - pooled["M"] / pooled["LUT"]
    out = dict(cases=cases, pooled_mae=pooled, H7=dict(wins=w7, n=len(cases), reduction=red,
               holds=bool(w7 >= 8 and red >= 0.10)), H8=dict(wins=w8, n=len(cases), holds=bool(w8 >= 8)),
               H13=dict(coverage=cov, holds=bool(0.7 <= cov <= 0.9)))
    json.dump(out, open(f"{RES}/pacific.json", "w"), indent=1)
    print({k: out[k] for k in ("pooled_mae", "H7", "H8", "H13")})


# ------------------------------------------------------------- VIIRS over East Asia
V = "https://noaa-nesdis-n20-pds.s3.amazonaws.com/"


def centre(k):
    import fsspec
    import h5py
    try:
        with fsspec.open(V + k, block_size=2**16, cache_type="readahead") as fo, h5py.File(fo, "r") as f:
            a = f.attrs
            g = lambda n: [float(a[f"geospatial_{p}_{n}"][0]) for p in
                           ("first_scanline_first_fov", "first_scanline_last_fov", "last_scanline_first_fov", "last_scanline_last_fov")]
            return k, float(np.mean(g("lat"))), float(np.mean(g("lon")))
    except Exception:
        return k, -999.0, -999.0


def viirs_granules(day):
    """Keys of NOAA-20 cloud-height granules 03:00-06:59 UTC whose swath centre lies over East Asia."""
    from concurrent.futures import ProcessPoolExecutor
    import requests
    keys = []
    for hh in (4, 5):
        r = requests.get(V, params={"list-type": 2, "prefix": f"VIIRS-JRR-CloudHeight/{day:%Y/%m/%d}/JRR-CloudHeight_v3r2_j01_s{day:%Y%m%d}{hh:02d}"}, timeout=60)
        keys += re.findall(r"<Key>([^<]+)</Key>", r.text)

    with ProcessPoolExecutor(10) as ex:
        cs = list(ex.map(centre, keys))
    (a, b), (c, d) = EASIA
    good = [(abs(la - 30) + 0.5 * abs(lo - 130), k) for k, la, lo in cs if a + 2 < la < b - 2 and c + 3 < lo < d - 3]
    return [k for _, k in sorted(good)[:2]]


def viirs_fetch():
    import h5py
    import requests
    os.makedirs(f"{OUT}/viirs", exist_ok=True)
    for kind, days in (("cal", VIIRS_CAL), ("test", VIIRS_TEST)):
        for day in days:
            for n, k in enumerate(viirs_granules(day)):
                path = f"{OUT}/viirs/{kind}_{day:%m%d}_{n}.npz"
                if os.path.exists(path):
                    continue
                tmp = f"/tmp/viirs_{os.getpid()}.nc"
                open(tmp, "wb").write(requests.get(V + k, timeout=600).content)
                with h5py.File(tmp, "r") as f:
                    sl = (slice(0, None, 4), slice(1000, 2200, 4))   # near-nadir third of the swath
                    h = f["CldTopHght"][sl].astype(np.float32) / 1000
                    la, lo = f["Latitude"][sl], f["Longitude"][sl]
                os.remove(tmp)
                stamp = re.search(r"_s(\d{12})", k).group(1)
                t = dt.datetime.strptime(stamp, "%Y%m%d%H%M")
                t = t.replace(minute=t.minute // 10 * 10)
                m = np.isfinite(h) & (h > 0) & (h < 20) & (la > EASIA[0][0] + 1) & (la < EASIA[0][1] - 1) \
                    & (lo > EASIA[1][0] + 1) & (lo < EASIA[1][1] - 1)
                if m.sum() < 500:
                    continue
                np.savez(path, h=h[m], lat=la[m], lon=lo[m], time=t.isoformat(), key=k)
                print(kind, day, k.split("/")[-1], int(m.sum()), flush=True)


def viirs_samples(kind, lut, ms):
    os.makedirs(f"{OUT}/viirs_rows", exist_ok=True)
    for p in sorted(glob.glob(f"{OUT}/viirs/{kind}_*.npz")):
        done = f"{OUT}/viirs_rows/{os.path.basename(p)}"
        if not os.path.exists(done):
            for row in viirs_compute(kind, lut, ms):
                name = row.pop("file")
                np.savez(f"{OUT}/viirs_rows/{name}", name=name, **row)
    for p in sorted(glob.glob(f"{OUT}/viirs_rows/{kind}_*.npz")):
        row = {k: (str(v) if v.dtype.kind == "U" else v) for k, v in np.load(p).items()}
        row["file"] = row.pop("name")
        yield row


def viirs_compute(kind, lut, ms):
    """One Himawari slot at a time; the networks run only on the window that holds the VIIRS pixels."""
    from learn.data import native, geometry, pack
    by_time = {}
    for p in sorted(glob.glob(f"{OUT}/viirs/{kind}_*.npz")):
        if os.path.exists(f"{OUT}/viirs_rows/{os.path.basename(p)}"):
            continue
        by_time.setdefault(str(np.load(p)["time"]), []).append(p)
    for t, paths in by_time.items():
        try:
            x, pix = native(dt.datetime.fromisoformat(t), EASIA)
        except Exception as e:
            print("FAILED", t, repr(e), flush=True)
            continue
        la, cz = geometry(pix, x.shape[1:], EASIA)
        x = pack(x)
        shutil.rmtree(os.environ["SATFUSION_CACHE"], ignore_errors=True)
        H, W = la.shape
        for p in paths:
            v = np.load(p)

            def at(h):
                r, c = pix(v["lat"], v["lon"], h)
                return np.clip(np.round(r).astype(int), 0, H - 1), np.clip(np.round(c).astype(int), 0, W - 1)

            # one parallax rule for every method: place the cloud at the look-up-table height
            hl = lut_apply(lut, x[B13][at(0.0)] / 100)
            r, c = at(hl)
            r0, c0 = max(0, r.min() - 32), max(0, c.min() - 32)
            win = (slice(r0, r.max() + 33), slice(c0, c.max() + 33))
            s = dict(x=x[(slice(None),) + win], lat=la[win], cz=cz[win])
            idx = (r - r0, c - c0)
            bt = s["x"][:, idx[0], idx[1]].astype(np.float32) / 100
            row = dict(file=os.path.basename(p), time=t, truth=v["h"].astype(np.float32), LUT=lut_apply(lut, bt[B13]),
                       bt=bt, lat=s["lat"][idx].astype(np.float32), cz=s["cz"][idx].astype(np.float32))
            for n, nets in ms.items():
                q, _ = predict(nets, s)
                row[n] = q[1][idx]
                if n == "M":
                    row["M_lo"], row["M_hi"] = q[0][idx], q[2][idx]
            print("sample", kind, row["file"], flush=True)
            yield row


def design(r, base):
    q, bt = r[base], r["bt"]
    return np.stack([np.ones_like(q), q, q * q / 10, (bt[3] - 250) / 30, (bt[3] - bt[4]) / 5, (bt[2] - bt[3]) / 5,
                     (bt[0] - bt[3]) / 20, r["lat"] / 45, r["cz"]], 1).astype(np.float64)


def fit_l1(A, y, lam=1e-3, iters=30):
    w = np.zeros(A.shape[1])
    sw = np.ones(len(y))
    for _ in range(iters):
        w = np.linalg.solve((A * sw[:, None]).T @ A + lam * len(y) * np.eye(A.shape[1]), (A * sw[:, None]).T @ y)
        sw = 1 / np.maximum(np.abs(A @ w - y), 0.1)
    return w


def viirs():
    torch.set_num_threads(4)
    lut, ms = lut_fit(), models()
    cal = list(viirs_samples("cal", lut, ms))
    corr = {}
    for base in ("M", "LUT"):
        A = np.concatenate([design(r, base) for r in cal])
        y = np.concatenate([r["truth"] - r[base] for r in cal])
        corr[base] = fit_l1(A, y)
    cases, pool = [], {}
    for r in viirs_samples("test", lut, ms):
        row = dict(file=r["file"], time=r["time"], n=len(r["truth"]))
        preds = {k: r[k] for k in ("LUT", "M", "M1", "PIX")}
        preds["M_polar"] = r["M"] + design(r, "M") @ corr["M"]
        preds["LUT_polar"] = r["LUT"] + design(r, "LUT") @ corr["LUT"]
        for k, v in preds.items():
            e = v - r["truth"]
            row[k] = dict(mae=float(np.abs(e).mean()), bias=float(e.mean()))
            pool.setdefault(k, []).append(np.abs(e))
        row["coverage80"] = float(((r["truth"] >= r["M_lo"]) & (r["truth"] <= r["M_hi"])).mean())
        cases.append(row)
        print(json.dumps(row), flush=True)
    pooled = {k: float(np.concatenate(v).mean()) for k, v in pool.items()}
    wins = sum(c["M"]["mae"] < c["LUT"]["mae"] for c in cases)
    red = 1 - pooled["M_polar"] / pooled["M"]
    out = dict(cases=cases, pooled_mae=pooled, n_cal=len(cal), corr={k: v.tolist() for k, v in corr.items()},
               H9=dict(wins=wins, n=len(cases), holds=bool(pooled["M"] < pooled["LUT"] and wins >= 0.75 * len(cases))),
               H10=dict(reduction=red, holds=bool(red >= 0.05)))
    json.dump(out, open(f"{RES}/viirs.json", "w"), indent=1)
    print({k: out[k] for k in ("pooled_mae", "H9", "H10")})


if __name__ == "__main__":
    os.makedirs(RES, exist_ok=True)
    {"pacific": pacific, "viirs-fetch": viirs_fetch, "viirs": viirs}[sys.argv[1]]()
