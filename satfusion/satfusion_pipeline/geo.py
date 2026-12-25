"""Readers for Himawari-9 HSD (L1b) and GOES-18 netCDF, plus the geostationary view geometry.

All data come from the anonymous NOAA open-data buckets on AWS.
"""
import bz2
import datetime as dt
import os
import re
import struct

import h5py
import numpy as np
import requests
from scipy.ndimage import map_coordinates

CACHE = os.environ.get("SATFUSION_CACHE", "/tmp/sfcache")
A, B = 6378.137, 6356.7523  # WGS84 semi-axes, km
SAT_R = 42164.0             # geostationary radius from Earth centre, km


def _get(url, path):
    if os.path.exists(path):
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    r = requests.get(url, timeout=600)
    r.raise_for_status()
    with open(path + ".part", "wb") as f:
        f.write(r.content)
    os.replace(path + ".part", path)
    return path


def _list(bucket, prefix):
    r = requests.get(f"https://{bucket}.s3.amazonaws.com/", params={"list-type": 2, "prefix": prefix}, timeout=60)
    r.raise_for_status()
    return re.findall(r"<Key>([^<]+)</Key>", r.text)


def view_angles(lat, lon, h_km, sub_lon):
    """Vector from the satellite to the point at geodetic (lat, lon) and height h: (toward-earth, east, north)."""
    phi, lam = np.radians(lat), np.radians(lon - sub_lon)
    e2 = 1 - (B / A) ** 2
    n = A / np.sqrt(1 - e2 * np.sin(phi) ** 2)
    px = (n + h_km) * np.cos(phi) * np.cos(lam)
    py = (n + h_km) * np.cos(phi) * np.sin(lam)
    pz = (n * (1 - e2) + h_km) * np.sin(phi)
    return SAT_R - px, py, pz


class Disk:
    """A crop of a full-disk image with its projection. `pix` maps view vectors to fractional array indices."""

    def __init__(self, data, sub_lon, pix):
        self.data, self.sub_lon, self._pix = data, sub_lon, pix

    def sample(self, lat, lon, h_km=0.0, order=1):
        row, col = self._pix(*view_angles(lat, lon, h_km, self.sub_lon))
        return map_coordinates(self.data, [row, col], order=order, mode="constant", cval=np.nan, prefilter=False)


# ---------------------------------------------------------------- Himawari-9
def _parse_hsd(raw):
    pos, blocks = 0, {}
    for _ in range(11):
        num, length = raw[pos], struct.unpack_from("<H", raw, pos + 1)[0]
        if num == 8 or num == 9 or num == 10:
            # variable-length blocks: 8 and 9 carry a 2-byte length, 10 a 4-byte length
            if num == 10:
                length = struct.unpack_from("<I", raw, pos + 1)[0]
        blocks[num] = (pos, length)
        pos += length
    header = pos
    o = blocks[2][0]
    ncol, nline = struct.unpack_from("<HH", raw, o + 5)
    o = blocks[3][0] + 3
    sub_lon, cfac, lfac, coff, loff = struct.unpack_from("<dIIff", raw, o)
    o = blocks[5][0]
    band, wl, _bits, err, outside, gain, offset = struct.unpack_from("<HdHHHdd", raw, o + 3)
    cal = struct.unpack_from("<9d", raw, o + 3 + 32)
    first_line = struct.unpack_from("<H", raw, blocks[7][0] + 5)[0]
    counts = np.frombuffer(raw, "<u2", ncol * nline, header).reshape(nline, ncol)
    rad = counts.astype(np.float32) * np.float32(gain) + np.float32(offset)
    bad = (counts == err) | (counts == outside)
    if band >= 7:  # brightness temperature, K
        c0, c1, c2, _C0, _C1, _C2, c, h, k = cal
        lam = wl * 1e-6
        rad = np.maximum(rad, 1e-6).astype(np.float64) * 1e6
        te = h * c / (k * lam) / np.log(2 * h * c**2 / (lam**5 * rad) + 1)
        val = (c0 + c1 * te + c2 * te**2).astype(np.float32)
    else:          # reflectance factor (albedo)
        val = rad * np.float32(cal[0])
    val[bad] = np.nan
    return val, dict(band=band, sub_lon=sub_lon, cfac=cfac, lfac=lfac, coff=coff, loff=loff,
                     first_line=first_line, ncol=ncol, nline=nline)


RES = {1: "R10", 2: "R10", 3: "R05", 4: "R10"}


def himawari(time: dt.datetime, band: int, lat_range, lon_range):
    """Load the segments of one band that cover the box (heights 0-20 km included)."""
    res = RES.get(band, "R20")
    nlines = {"R05": 22000, "R10": 11000, "R20": 5500}[res]
    cfac = {"R05": 81865099, "R10": 40932549, "R20": 20466275}[res]
    lat, lon = np.meshgrid(np.linspace(*lat_range, 30), np.linspace(*lon_range, 30))
    sx, sy, sz = view_angles(lat, lon, 0.0, 140.7)
    ydeg = np.degrees(np.arcsin(sz / np.sqrt(sx**2 + sy**2 + sz**2)))
    line = (nlines + 1) / 2 - ydeg * cfac / 65536
    seg_h = nlines // 10
    segs = range(max(1, int((line.min() - 60) // seg_h) + 1), min(10, int((line.max() + 60) // seg_h) + 1) + 1)
    parts = []
    for s in segs:
        name = f"HS_H09_{time:%Y%m%d_%H%M}_B{band:02d}_FLDK_{res}_S{s:02d}10.DAT.bz2"
        key = f"AHI-L1b-FLDK/{time:%Y/%m/%d/%H%M}/{name}"
        path = _get(f"https://noaa-himawari9.s3.amazonaws.com/{key}", f"{CACHE}/h9/{name}")
        with open(path, "rb") as f:
            parts.append(_parse_hsd(bz2.decompress(f.read())))
    data = np.concatenate([p[0] for p in parts], 0)
    m = parts[0][1]

    def pix(sx, sy, sz):
        xdeg = np.degrees(np.arctan2(sy, sx))
        yd = np.degrees(np.arcsin(sz / np.sqrt(sx**2 + sy**2 + sz**2)))
        col = m["coff"] + xdeg * m["cfac"] / 65536 - 1
        row = m["loff"] - yd * m["lfac"] / 65536 - m["first_line"]
        return row, col

    return Disk(data, m["sub_lon"], pix)


# ---------------------------------------------------------------- GOES-18
def _goes_key(product, time, band=None):
    keys = _list("noaa-goes18", f"{product}/{time:%Y/%j/%H}/")
    tag = f"_s{time:%Y%j%H%M}"
    keys = [k for k in keys if tag in k and (band is None or f"C{band:02d}_" in k)]
    if not keys:
        raise FileNotFoundError(f"{product} {time} band={band}")
    return keys[0]


def _attr(v, name, default=None):
    if name not in v.attrs:
        return default
    a = v.attrs[name]
    return a.item() if hasattr(a, "item") and a.size == 1 else (a[0] if hasattr(a, "__len__") else a)


def _scaled(v, sl=slice(None)):
    raw = v[sl]
    if _attr(v, "_Unsigned") in (b"true", "true"):
        raw = raw.view(raw.dtype.str.replace("i", "u"))
    fill = _attr(v, "_FillValue")
    out = raw.astype(np.float32) * np.float32(_attr(v, "scale_factor", 1.0)) + np.float32(_attr(v, "add_offset", 0.0))
    if fill is not None:
        out[v[sl] == fill] = np.nan
    return out


def goes(time: dt.datetime, lat_range, lon_range, product="ABI-L2-CMIPF", var="CMI", band=13):
    key = _goes_key(product, time, band if product == "ABI-L2-CMIPF" else None)
    path = _get(f"https://noaa-goes18.s3.amazonaws.com/{key}", f"{CACHE}/g18/{os.path.basename(key)}")
    with h5py.File(path, "r") as f:
        x, y = _scaled(f["x"]).astype(np.float64), _scaled(f["y"]).astype(np.float64)
        p = f["goes_imager_projection"]
        sub_lon = float(_attr(p, "longitude_of_projection_origin"))
        dx, dy = (x[-1] - x[0]) / (len(x) - 1), (y[-1] - y[0]) / (len(y) - 1)
        lat, lon = np.meshgrid(np.linspace(*lat_range, 30), np.linspace(*lon_range, 30))
        sx, sy, sz = view_angles(lat, lon, 0.0, sub_lon)
        cx = (np.arcsin(sy / np.sqrt(sx**2 + sy**2 + sz**2)) - x[0]) / dx
        ry = (np.arctan2(sz, sx) - y[0]) / dy
        r0, r1 = max(0, int(ry.min()) - 80), min(len(y), int(ry.max()) + 80)
        c0, c1 = max(0, int(cx.min()) - 80), min(len(x), int(cx.max()) + 80)
        data = _scaled(f[var], (slice(r0, r1), slice(c0, c1)))

    def pix(sx, sy, sz):
        xa = np.arcsin(sy / np.sqrt(sx**2 + sy**2 + sz**2))
        ya = np.arctan2(sz, sx)
        return (ya - y[0]) / dy - r0, (xa - x[0]) / dx - c0

    return Disk(data, sub_lon, pix)
