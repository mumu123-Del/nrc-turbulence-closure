"""GEFS / GEFS-Aerosols reader (AWS noaa-gefs-pds) using GRIB byte ranges, plus the H6 transport test.

    python -m satfusion_pipeline.gefs h6
"""
import datetime as dt
import json
import sys
from concurrent.futures import ThreadPoolExecutor

import eccodes
import numpy as np
import requests
from scipy.ndimage import map_coordinates

B = "https://noaa-gefs-pds.s3.amazonaws.com/"
HYB = "https://noaa-nws-global-pds.s3.amazonaws.com/fix/am/20220805/global_hyblev.l65.txt"
REGIONS = {"eastasia": ((20, 45), (100, 140)), "sahara_atlantic": ((5, 30), (-45, 5)),
           "north_india": ((15, 35), (65, 95))}
STARTS = ["2026-11-15", "2026-11-25", "2026-12-05", "2026-12-15"]
_session = requests.Session()


def url(kind, day: dt.datetime, fh):
    d = f"gefs.{day:%Y%m%d}/{day:%H}/"
    if kind == "aod":
        return B + d + f"chem/pgrb2ap25/gefs.chem.t{day:%H}z.a2d_0p25.f{fh:03d}.grib2"
    if kind == "aero3d":
        return B + d + f"chem/pgrb2ap5/gefs.chem.t{day:%H}z.a3d_0p50.f{fh:03d}.grib2"
    return B + d + f"atmos/pgrb2ap5/gec00.t{day:%H}z.pgrb2a.0p50.f{fh:03d}"


def records(u, want):
    """Download the messages whose idx line satisfies `want(line)`; returns [(line, lats, lons, values)]."""
    r = _session.get(u + ".idx", timeout=120)
    r.raise_for_status()
    lines = r.text.strip().split("\n")
    starts = [int(x.split(":")[1]) for x in lines]

    def one(i):
        end = str(starts[i + 1] - 1) if i + 1 < len(lines) else ""
        m = _session.get(u, headers={"Range": f"bytes={starts[i]}-{end}"}, timeout=300)
        m.raise_for_status()
        return lines[i], m.content

    with ThreadPoolExecutor(8) as ex:
        raw = list(ex.map(one, [i for i, x in enumerate(lines) if want(x)]))
    out = []
    for line, content in raw:
        g = eccodes.codes_new_from_message(content)
        ni, nj = eccodes.codes_get(g, "Ni"), eccodes.codes_get(g, "Nj")
        v = eccodes.codes_get_values(g).reshape(nj, ni)
        la0 = eccodes.codes_get(g, "latitudeOfFirstGridPointInDegrees")
        lats = np.linspace(la0, -la0, nj)
        lons = np.arange(ni) * (360 / ni)
        eccodes.codes_release(g)
        out.append((line, lats, lons, v))
    return out


def crop(lats, lons, v, box, res):
    la = np.arange(box[0][0], box[0][1] + 1e-9, res)
    lo = np.arange(box[1][0], box[1][1] + 1e-9, res)
    dlat, dlon = lats[1] - lats[0], lons[1] - lons[0]
    r = np.round((la - lats[0]) / dlat).astype(int)
    c = np.round((lo % 360) / dlon).astype(int) % len(lons)
    return v[np.ix_(r, c)]


def is_aod(line):
    return ":AOTK:" in line and "Total aerosol" in line and ">=5.45e-07,<=5.65e-07" in line


def winds(day, fh, box, levels=(850,), res=0.5):
    tags = [f":{n}:{p} mb:" for p in levels for n in ("UGRD", "VGRD")]
    recs = records(url("atmos", day, fh), lambda x: any(t in x for t in tags))
    d = {(x.split(":")[3], int(x.split(":")[4].split()[0])): crop(a, o, v, box, res) for x, a, o, v in recs}
    return {p: (d[("UGRD", p)], d[("VGRD", p)]) for p in levels}


def level_pressure(ps_hpa=1013.25):
    """Mid-layer pressure (hPa) of the 64 model layers, level 1 nearest the surface."""
    t = _session.get(HYB, timeout=60).text.split("\n")
    n = int(t[0].split()[1])
    ab = np.array([x.split()[:2] for x in t[1:n + 2]], float)
    iface = ab[:, 0] / 100 + ab[:, 1] * ps_hpa
    return 0.5 * (iface[:-1] + iface[1:])


def advect(box, field, u3h, v3h, hours, res=0.5, sub=1.0):
    """Backward trajectories on a regular lat/lon grid; winds are given every 3 h."""
    la = np.arange(box[0][0], box[0][1] + 1e-9, res)
    lo = np.arange(box[1][0], box[1][1] + 1e-9, res)
    x, y = np.meshgrid(lo, la)
    idx = lambda: [(y - la[0]) / res, (x - lo[0]) / res]
    t = hours
    while t > 0:
        mid = (t - sub / 2) / 3
        i = min(int(mid), len(u3h) - 2)
        w = mid - i
        u = map_coordinates((1 - w) * u3h[i] + w * u3h[i + 1], idx(), order=1, mode="nearest")
        v = map_coordinates((1 - w) * v3h[i] + w * v3h[i + 1], idx(), order=1, mode="nearest")
        y = y - v * 3600 * sub / 111_195
        x = x - u * 3600 * sub / (111_195 * np.cos(np.radians(y)))
        t -= sub
    return map_coordinates(field, idx(), order=1, mode="nearest")


def h6():
    cases = []
    for date in STARTS:
        t0 = dt.datetime.strptime(date, "%Y-%m-%d")
        g0 = records(url("aod", t0, 0), is_aod)[0]
        g1 = records(url("aod", t0 + dt.timedelta(hours=12), 0), is_aod)[0]
        w = {fh: records(url("atmos", t0, fh), lambda x: ":UGRD:850 mb:" in x or ":VGRD:850 mb:" in x)
             for fh in range(0, 13, 3)}
        for name, box in REGIONS.items():
            now = crop(*g0[1:], box, 0.5)
            truth = crop(*g1[1:], box, 0.5)
            uv = [[crop(*r[1:], box, 0.5) for r in sorted(w[fh], key=lambda r: ":VGRD:" in r[0])] for fh in w]
            pred = advect(box, now, [a[0] for a in uv], [a[1] for a in uv], 12)
            m = np.zeros(now.shape, bool)
            m[4:-4, 4:-4] = True
            r = lambda z: float(np.sqrt(np.mean((z[m] - truth[m]) ** 2)))
            c = dict(region=name, date=date, rmse_advect=r(pred), rmse_persistence=r(now))
            cases.append(c)
            print(c, flush=True)
    wins = sum(c["rmse_advect"] < c["rmse_persistence"] for c in cases)
    json.dump(dict(cases=cases, wins=wins, n=len(cases), H6=wins >= 9),
              open("satfusion_results/aerosol_h6.json", "w"), indent=1)
    print("wins", wins, "of", len(cases), "H6", wins >= 9)


if __name__ == "__main__":
    h6()
