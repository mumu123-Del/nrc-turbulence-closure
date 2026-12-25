"""Export the web viewer's data: stereo cloud evolution, native band images, 3-D fine aerosol.

    python -m satfusion_pipeline.export clouds OUT
    python -m satfusion_pipeline.export aerosol OUT
    python -m satfusion_pipeline.export results OUT
"""
import base64
import datetime as dt
import json
import os
import sys

import numpy as np
from PIL import Image
from scipy.ndimage import uniform_filter

from . import gefs, geo
from .evaluate import TROP, scene, T
from .nowcast import flow

BOX = TROP
FRAMES = [T("2026-12-05 00:00") + dt.timedelta(minutes=20 * i) for i in range(7)]


def block(x, k, fn):
    h, w = (x.shape[0] - 1) // k + 1, (x.shape[1] - 1) // k + 1
    pad = np.pad(x, ((0, h * k - x.shape[0]), (0, w * k - x.shape[1])), mode="edge")
    return fn(pad.reshape(h, k, w, k).swapaxes(1, 2).reshape(h, w, k * k), axis=-1)


def clouds(out):
    frames = []
    for n, t in enumerate(FRAMES):
        s = scene(BOX, t)
        cloudy = (s["bcm"] == 1)
        v = s["valid"] & (s["height"] > -0.5)
        bt = np.nan_to_num(s["bt"], nan=300.0)
        # BT -> height lookup calibrated on this scene's own stereo matches (used only to fill gaps)
        m = v & cloudy
        edges = np.arange(180, 311, 3.0)
        which = np.digitize(bt, edges)
        lut = np.full(len(edges) + 1, np.nan)
        for i in range(len(lut)):
            sel = m & (which == i)
            if sel.sum() > 100:
                lut[i] = np.median(s["height"][sel])
        ok = np.isfinite(lut)
        lut = np.interp(np.arange(len(lut)), np.flatnonzero(ok), lut[ok])
        h = np.where(v, np.where(v, s["height"], np.nan), np.where(cloudy, lut[which], 0.0))
        flag = np.where(v, 255, np.where(cloudy, 128, 0))
        k = 5  # 0.02 deg -> 0.1 deg
        med_h = block(h, k, np.median)
        meas = block((flag == 255).astype(np.float32), k, np.mean)
        cl = block((flag > 0).astype(np.float32), k, np.mean)
        fl = np.where(meas >= 0.4, 255, np.where(cl >= 0.4, 128, 0))
        bts = block(bt, k, np.mean)
        rgb = np.stack([np.clip(med_h / 20 * 255, 0, 255), fl, np.clip((bts - 180) / 140 * 255, 0, 255)], -1)
        Image.fromarray(rgb.round().astype(np.uint8)).save(f"{out}/frame{n}.png", optimize=True)
        # cloud motion between t-10 min and t on a 0.04 deg grid, exported every 1 deg as km/h (east, north)
        lat, lon = s["lat"][::2, ::2], s["lon"][::2, ::2]
        prev = geo.himawari(t - dt.timedelta(minutes=10), 13, *BOX).sample(lat, lon)
        now = s["h9"].sample(lat, lon)
        u, w = flow(prev, now)
        u, w = uniform_filter(u, 15)[12::25, 12::25], uniform_filter(w, 15)[12::25, 12::25]
        kmh_x = u * 0.04 * 111.2 * np.cos(np.radians(lat[12::25, 12::25])) * 6
        kmh_y = -w * 0.04 * 111.2 * 6
        frames.append(dict(time=t.strftime("%Y-%m-%dT%H:%MZ"), file=f"frame{n}.png",
                           measuredFraction=round(float((fl == 255).mean()), 3),
                           flow=dict(rows=u.shape[0], cols=u.shape[1], u=np.round(kmh_x, 1).ravel().tolist(),
                                     v=np.round(kmh_y, 1).ravel().tolist())))
        size = [int(med_h.shape[1]), int(med_h.shape[0])]
        if n == 0:
            bands(out, t, s)
        print(t, size, frames[-1]["measuredFraction"], flush=True)
    json.dump(dict(box=dict(lat=BOX[0], lon=BOX[1]), size=size, maxHeightKm=20, frames=frames),
              open(f"{out}/clouds.json", "w"))


def bands(out, t, s):
    lat, lon = s["lat"][::2, ::2], s["lon"][::2, ::2]
    h9 = lambda b: geo.himawari(t, b, *BOX).sample(lat, lon)
    g = lambda b: geo.goes(t, *BOX, band=b).sample(lat, lon)

    def save(name, x, lo, hi, gamma=1.0):
        y = np.clip((x - lo) / (hi - lo), 0, 1) ** gamma
        Image.fromarray((np.nan_to_num(y) * 255).astype(np.uint8)).save(f"{out}/{name}.png", optimize=True)

    items = []
    def add(name, label, x, lo, hi, gamma=1.0):
        save(name, x, lo, hi, gamma)
        items.append(dict(file=f"{name}.png", label=label))

    b13 = h9(13)
    add("h9_b01", "Himawari-9 B01 0.47µm 可见光", h9(1), 0, 1.0, 0.6)
    add("h9_b07", "Himawari-9 B07 3.9µm 短波红外", h9(7), 330, 210)
    add("h9_b08", "Himawari-9 B08 6.2µm 高层水汽", h9(8), 260, 200)
    add("h9_b13", "Himawari-9 B13 10.4µm 长波红外", b13, 300, 190)
    add("h9_split", "Himawari-9 B13−B15 分裂窗（薄卷云）", b13 - h9(15), -1, 8)
    add("g18_b02", "GOES-18 B02 0.64µm 可见光", g(2), 0, 1.0, 0.6)
    add("g18_b13", "GOES-18 B13 10.3µm 长波红外", g(13), 300, 190)
    json.dump(dict(time=t.strftime("%Y-%m-%dT%H:%MZ"), box=dict(lat=BOX[0], lon=BOX[1]), items=items),
              open(f"{out}/bands.json", "w"), ensure_ascii=False)


AERO_REGIONS = {"eastasia": ((15, 50), (95, 145)), "sahara": ((0, 35), (-40, 10))}
LEVELS = [1, 5, 9, 13, 17, 21, 25, 29, 33]
WIND_P = (925, 850, 700, 500, 250)


def b64(x):
    return base64.b64encode(np.ascontiguousarray(x).tobytes()).decode()


def aerosol(out):
    day = dt.datetime(2026, 12, 24)
    hours = list(range(0, 49, 6))
    pmid = gefs.level_pressure()
    data = {n: dict(box=dict(lat=b[0], lon=b[1]), res=1.0, times=[], mass=[], aod=[], wind=[])
            for n, b in AERO_REGIONS.items()}
    for fh in hours:
        lv = {f":{k} hybrid level:" for k in LEVELS}
        recs = gefs.records(gefs.url("aero3d", day, fh), lambda x: ":PMTF:" in x and any(t in x for t in lv))
        aod = gefs.records(gefs.url("aod", day, fh), gefs.is_aod)[0]
        for name, box in AERO_REGIONS.items():
            mass = []
            for k in LEVELS:
                f = sum(gefs.crop(a, o, v, box, 1.0) for x, a, o, v in recs if f":{k} hybrid level:" in x)
                mass.append(f)
            w = gefs.winds(day, fh, box, WIND_P, 1.0)
            d = data[name]
            d["times"].append((day + dt.timedelta(hours=fh)).strftime("%Y-%m-%dT%H:%MZ"))
            d["mass"].append(np.stack(mass))
            d["aod"].append(gefs.crop(*aod[1:], box, 1.0))
            d["wind"].append(np.stack([np.stack(w[p]) for p in WIND_P]))
        print("aerosol f", fh, flush=True)
    z = 44.33 * (1 - (pmid / 1013.25) ** 0.1903)
    for name, d in data.items():
        mass = np.stack(d["mass"])
        top = float(np.percentile(mass, 99.5))
        aodm = np.stack(d["aod"])
        rows, cols = aodm.shape[1:]
        j = dict(box=d["box"], res=1.0, rows=rows, cols=cols, times=d["times"], cycle="GEFS-Aerosols 2026-12-24 00Z",
                 levels=[dict(model=k, hPa=round(float(pmid[k - 1])), km=round(float(z[k - 1]), 2),
                              meanRaw=float(mass[:, i].mean())) for i, k in enumerate(LEVELS)],
                 massMax=top, mass=b64((np.clip(mass / top, 0, 1) ** 0.5 * 255).astype(np.uint8)),
                 aodMax=float(aodm.max()), aod=b64((aodm / aodm.max() * 255).astype(np.uint8)),
                 windHPa=list(WIND_P), wind=b64(np.clip(np.stack(d["wind"]), -127, 127).astype(np.int8)))
        json.dump(j, open(f"{out}/aerosol_{name}.json", "w"))
        print(name, "massMax", top, "levels", [(l["hPa"], l["km"], f"{l['meanRaw']:.3g}") for l in j["levels"]])


def results(out):
    st = json.load(open("satfusion_results/stereo_test.json"))
    h6 = json.load(open("satfusion_results/aerosol_h6.json"))
    json.dump(dict(stereo=st, h6=h6), open(f"{out}/results.json", "w"))


if __name__ == "__main__":
    os.makedirs(sys.argv[2], exist_ok=True)
    dict(clouds=clouds, aerosol=aerosol, results=results)[sys.argv[1]](sys.argv[2])
