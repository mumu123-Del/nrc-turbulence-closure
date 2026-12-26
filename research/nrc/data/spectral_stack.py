"""Satellite spectral stack: the multi-band observation model of NRC.

The central design decision of NRC.  WeatherNext 3 / GenCast ingest only the
model state of a reanalysis (ERA5 / HRES) - the *observations* never enter
training except through that proxy.  NRC instead ingests, per training
window, a *stack* of observation-like channels:

  * 16 geostationary Imager bands (Himawari-9 / GOES-R ABI class) - the
    "static frame + movie" stack, 10 min cadence,
  * 5 microwave sounder channels (ATMS/HSB class, 23.8-183 GHz) - penetrate
    cloud, see the whole column, resolve the eyewall diabatic structure,
  * 4 polar-orbiting imagers (VIIRS/MODIS, day-night band, 375-750 m) plus
    a cloud radar (CloudSat-CPR) and a lidar (CALIPSO) profile,
  * 1 scatterometer vector-wind field.

Each band carries *physics metadata* - central wavelength, vertical
sensitivity peak, kernel width, cloud penetration, water-vapour weight,
polarisation, noise - which the encoder turns into a per-band embedding.  So
the network is told which layer of the atmosphere each radiance constrains,
instead of having to rediscover radiative transfer from data.

Everything here is used for **training as input/target**, never as a
correction applied to a finished forecast.
"""

from __future__ import annotations

from typing import Dict, List

from ..arraylib import xp, to_numpy

# ------------------------------------------------------------------ catalogue

GEO_BANDS: List[Dict] = [
    # name, wavelength [nm], kind, peak level [hPa], kernel width [dex],
    # cloud penetration (0 = opaque, 1 = transparent), cloud extinction
    # coefficient, channel noise [K], water-vapour weight, role
    {"name": "vis_red", "wavelength_nm": 640, "kind": "solar", "p_peak_hpa": 900.0,
     "kernel_width_dex": 0.5, "cloud_penetration": 0.05, "cloud_beta": 3.0,
     "sigma_k": 4.0, "wv_weight": 0.0, "role": "cloud-top texture / mesovortices"},
    {"name": "vis_veg", "wavelength_nm": 860, "kind": "solar", "p_peak_hpa": 900.0,
     "kernel_width_dex": 0.5, "cloud_penetration": 0.08, "cloud_beta": 2.5,
     "sigma_k": 4.0, "wv_weight": 0.0, "role": "eyewall cloud asymmetry"},
    {"name": "nir_1_6", "wavelength_nm": 1610, "kind": "solar", "p_peak_hpa": 800.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.25, "cloud_beta": 1.4,
     "sigma_k": 3.0, "wv_weight": 0.0, "role": "particle size / glaciation"},
    {"name": "nir_2_2", "wavelength_nm": 2240, "kind": "solar", "p_peak_hpa": 700.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.35, "cloud_beta": 1.0,
     "sigma_k": 3.0, "wv_weight": 0.0, "role": "raindrop size proxy"},
    {"name": "ir_3_9", "wavelength_nm": 3900, "kind": "ir", "p_peak_hpa": 850.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.35, "cloud_beta": 1.2,
     "sigma_k": 1.5, "wv_weight": 0.2, "role": "fog / low cloud, sunglint"},
    {"name": "wv_6_2", "wavelength_nm": 6200, "kind": "ir", "p_peak_hpa": 350.0,
     "kernel_width_dex": 0.5, "cloud_penetration": 0.45, "cloud_beta": 0.6,
     "sigma_k": 1.2, "wv_weight": 1.0, "role": "upper-level outflow / dry air"},
    {"name": "wv_7_0", "wavelength_nm": 7000, "kind": "ir", "p_peak_hpa": 450.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.4, "cloud_beta": 0.7,
     "sigma_k": 1.2, "wv_weight": 1.0, "role": "mid-level moisture, dry slots"},
    {"name": "wv_7_3", "wavelength_nm": 7300, "kind": "ir", "p_peak_hpa": 600.0,
     "kernel_width_dex": 0.7, "cloud_penetration": 0.35, "cloud_beta": 0.8,
     "sigma_k": 1.3, "wv_weight": 1.0, "role": "low-level moisture inflow"},
    {"name": "ir_8_6", "wavelength_nm": 8600, "kind": "ir", "p_peak_hpa": 750.0,
     "kernel_width_dex": 0.7, "cloud_penetration": 0.3, "cloud_beta": 1.0,
     "sigma_k": 1.0, "wv_weight": 0.3, "role": "SO2 / thin cirrus, overshooting tops"},
    {"name": "ir_9_6", "wavelength_nm": 9600, "kind": "ir", "p_peak_hpa": 80.0,
     "kernel_width_dex": 0.8, "cloud_penetration": 0.5, "cloud_beta": 0.5,
     "sigma_k": 2.0, "wv_weight": 0.6, "role": "ozone, stratospheric warm anomaly"},
    {"name": "ir_10_4", "wavelength_nm": 10400, "kind": "ir", "p_peak_hpa": 900.0,
     "kernel_width_dex": 0.55, "cloud_penetration": 0.1, "cloud_beta": 2.2,
     "sigma_k": 0.7, "wv_weight": 0.1, "role": "IR window: eye / eyewall BT"},
    {"name": "ir_11_2", "wavelength_nm": 11200, "kind": "ir", "p_peak_hpa": 880.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.12, "cloud_beta": 2.0,
     "sigma_k": 0.7, "wv_weight": 0.1, "role": "window split: cloud height"},
    {"name": "ir_12_4", "wavelength_nm": 12400, "kind": "ir", "p_peak_hpa": 800.0,
     "kernel_width_dex": 0.7, "cloud_penetration": 0.2, "cloud_beta": 1.6,
     "sigma_k": 0.9, "wv_weight": 0.4, "role": "split window: low-level moisture"},
    {"name": "co2_13_3", "wavelength_nm": 13300, "kind": "ir", "p_peak_hpa": 250.0,
     "kernel_width_dex": 1.0, "cloud_penetration": 0.5, "cloud_beta": 0.5,
     "sigma_k": 1.4, "wv_weight": 0.2, "role": "CO2 slicing: cloud-top pressure"},
    {"name": "ir_cirrus", "wavelength_nm": 13800, "kind": "ir", "p_peak_hpa": 300.0,
     "kernel_width_dex": 0.8, "cloud_penetration": 0.45, "cloud_beta": 0.6,
     "sigma_k": 1.6, "wv_weight": 1.0, "role": "thin cirrus / outflow canopy"},
]

MICROWAVE_BANDS: List[Dict] = [
    {"name": "mw_23_8", "wavelength_nm": 1.26e7, "kind": "microwave", "p_peak_hpa": 950.0,
     "kernel_width_dex": 1.0, "cloud_penetration": 0.9, "cloud_beta": 0.05,
     "sigma_k": 1.5, "wv_weight": 1.0, "role": "column water vapour, rain"},
    {"name": "mw_31_4", "wavelength_nm": 9.55e6, "kind": "microwave", "p_peak_hpa": 900.0,
     "kernel_width_dex": 1.0, "cloud_penetration": 0.9, "cloud_beta": 0.06,
     "sigma_k": 1.5, "wv_weight": 0.6, "role": "liquid water path, rain rate"},
    {"name": "mw_50_3", "wavelength_nm": 5.96e6, "kind": "microwave", "p_peak_hpa": 500.0,
     "kernel_width_dex": 0.8, "cloud_penetration": 1.0, "cloud_beta": 0.02,
     "sigma_k": 0.8, "wv_weight": 0.1, "role": "warm-core anomaly / surface wind"},
    {"name": "mw_88_0", "wavelength_nm": 3.41e6, "kind": "microwave", "p_peak_hpa": 850.0,
     "kernel_width_dex": 0.9, "cloud_penetration": 0.7, "cloud_beta": 0.25,
     "sigma_k": 1.2, "wv_weight": 0.4, "role": "eyewall precipitation ice"},
    {"name": "mw_183_7", "wavelength_nm": 1.636e6, "kind": "microwave", "p_peak_hpa": 400.0,
     "kernel_width_dex": 0.6, "cloud_penetration": 0.85, "cloud_beta": 0.08,
     "sigma_k": 1.3, "wv_weight": 1.0, "role": "3-layer water vapour sounding"},
]

POLAR_BANDS: List[Dict] = [
    {"name": "viirs_dnb", "wavelength_nm": 700, "kind": "solar", "p_peak_hpa": 900.0,
     "kernel_width_dex": 0.4, "cloud_penetration": 0.05, "cloud_beta": 3.0,
     "sigma_k": 5.0, "wv_weight": 0.0, "role": "day/night band: 375 m mesovortices"},
    {"name": "viirs_11um", "wavelength_nm": 11000, "kind": "ir", "p_peak_hpa": 900.0,
     "kernel_width_dex": 0.5, "cloud_penetration": 0.1, "cloud_beta": 2.2,
     "sigma_k": 0.6, "wv_weight": 0.1, "role": "375 m IR: eye/eyewall structure"},
    {"name": "cloudsat_cpr", "wavelength_nm": 3.2e6, "kind": "radar", "p_peak_hpa": 600.0,
     "kernel_width_dex": 0.3, "cloud_penetration": 0.95, "cloud_beta": 0.02,
     "sigma_k": 3.0, "wv_weight": 0.0, "role": "vertical cloud profile / eyewall tilt"},
    {"name": "calipso_532", "wavelength_nm": 532, "kind": "lidar", "p_peak_hpa": 500.0,
     "kernel_width_dex": 0.3, "cloud_penetration": 0.9, "cloud_beta": 0.05,
     "sigma_k": 3.0, "wv_weight": 0.0, "role": "aerosol extinction profile / CALIPSO"},
]

SCATTEROMETER = {
    "name": "scatterometer", "kind": "scatterometer", "wavelength_nm": 5.5e7,
    "role": "10 m vector wind, eyewall inflow, cold wake curl",
}

BAND_STACK: List[Dict] = GEO_BANDS + MICROWAVE_BANDS + POLAR_BANDS


def band_names() -> List[str]:
    return [b["name"] for b in BAND_STACK]


def band_metadata_matrix() -> "xp.ndarray":
    """(n_bands, 7) physical metadata matrix used by the band encoder.

    Columns: log10(wavelength/nm), log10(p_peak/hPa), kernel width,
    cloud penetration, log10(cloud beta), channel noise, water-vapour weight.
    """
    import numpy as np

    rows = []
    for b in BAND_STACK:
        rows.append([
            float(np.log10(max(b["wavelength_nm"], 1.0))),
            float(np.log10(max(b["p_peak_hpa"], 1.0))),
            float(b["kernel_width_dex"]),
            float(b["cloud_penetration"]),
            float(np.log10(max(b.get("cloud_beta", 0.1), 1e-3))),
            float(b["sigma_k"]),
            float(b.get("wv_weight", 0.0)),
        ])
    return xp.asarray(rows)


def band_group(name: str) -> str:
    if name in [b["name"] for b in GEO_BANDS]:
        return "geostationary"
    if name in [b["name"] for b in MICROWAVE_BANDS]:
        return "microwave"
    return "polar"


def describe_stack() -> List[Dict]:
    out = []
    for b in BAND_STACK:
        out.append({
            "name": b["name"],
            "group": band_group(b["name"]),
            "wavelength_nm": b["wavelength_nm"],
            "kind": b["kind"],
            "p_peak_hpa": b["p_peak_hpa"],
            "cloud_penetration": b["cloud_penetration"],
            "noise_k": b["sigma_k"],
            "role": b["role"],
        })
    return out()


__all__ = ["GEO_BANDS", "MICROWAVE_BANDS", "POLAR_BANDS", "SCATTEROMETER", "BAND_STACK",
           "band_names", "band_metadata_matrix", "band_group", "describe_stack"]
