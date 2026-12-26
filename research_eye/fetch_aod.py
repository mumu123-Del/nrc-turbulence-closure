"""GEFS-Aerosol total and dust AOD(550nm) valid near each 2021-2024 GMI overpass, from a cycle that started >=5 h before.
Stored as 1-degree global fields.  usage: python fetch_aod.py gmi.txt outdir"""
import os, re, sys, time, datetime as dt
from concurrent.futures import ThreadPoolExecutor
import eccodes, numpy as np, requests

S = requests.Session()


def get(url, **kw):
    for k in range(4):
        try:
            r = S.get(url, timeout=60, **kw)
            r.raise_for_status()
            return r
        except Exception:
            if k == 3:
                raise
            time.sleep(1 + 2 * k)


def key_of(name):
    t = dt.datetime.strptime(name.split("_")[-1][:14], "%Y%m%d%H%M%S")
    c = t - dt.timedelta(hours=5)
    c = c.replace(hour=c.hour // 6 * 6, minute=0, second=0)
    f = int(round((t - c).total_seconds() / 3600 / 3)) * 3
    return f"{c:%Y%m%d%H}_{f:03d}"


def one(key):
    out = f"{OUT}/{key}.npy"
    if os.path.exists(out):
        return 1
    d, h, f = key[:8], key[8:10], key[11:]
    url = f"https://noaa-gefs-pds.s3.amazonaws.com/gefs.{d}/{h}/chem/pgrb2ap25/gefs.chem.t{h}z.a2d_0p25.f{f}.grib2"
    try:
        lines = get(url + ".idx").text.strip().split("\n")
        start = [int(x.split(":")[1]) for x in lines]
        res = []
        for sp in ("aerosol=Total aerosol", "aerosol=Dust dry"):
            k = next(n for n, x in enumerate(lines)
                     if x.split(":")[3] == "AOTK" and sp.lower() in x.lower() and "aerosol_wavelength >=5.45e-07" in x)
            buf = get(url, headers={"Range": f"bytes={start[k]}-{start[k + 1] - 1}"}).content
            g = eccodes.codes_new_from_message(buf)
            ni, nj = eccodes.codes_get(g, "Ni"), eccodes.codes_get(g, "Nj")
            assert eccodes.codes_get(g, "latitudeOfFirstGridPointInDegrees") > 0
            a = eccodes.codes_get_values(g).reshape(nj, ni)[:720]
            eccodes.codes_release(g)
            res.append(a.reshape(180, 4, 360, 4).mean((1, 3)))      # row 0 = 90N, col 0 = 0E
        np.save(out, np.stack(res).astype(np.float16))
        return 1
    except Exception as e:
        print("FAIL", key, repr(e)[:100], flush=True)
        return 0


if __name__ == "__main__":
    OUT = sys.argv[2]
    os.makedirs(OUT, exist_ok=True)
    names = [l.split()[0] for l in open(sys.argv[1]).read().split("\n")]
    keys = sorted({key_of(os.path.basename(n)[:-3]) for n in names if n.split("/")[2] >= "2021"})
    print(len(keys), flush=True)
    with ThreadPoolExecutor(6) as ex:
        for i, _ in enumerate(ex.map(one, keys)):
            if i % 200 == 0:
                print(i, flush=True)
    print("DONE")
