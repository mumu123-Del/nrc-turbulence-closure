"""Shared constants: period, splits, leads, paths.  Frozen together with PREREGISTRATION.md."""
import datetime as dt
import os

import numpy as np

DATA = os.environ.get("OMNI_DATA", "/tmp/od")
UTC = dt.timezone.utc
LEADS = (1, 6, 12, 24)
QS = (0.1, 0.25, 0.5, 0.75, 0.9)
STATS = ("mean", "p10", "p25", "p50", "p75", "p90")  # order of the WN3 `statistic` axis

# all after the training cut-off of production WeatherNext 3 (2026-06-30)
SPLITS = {"train": (dt.datetime(2026, 7, 1, 2), dt.datetime(2026, 10, 14), 53),
          "val": (dt.datetime(2026, 10, 16, 5), dt.datetime(2026, 11, 8), 35),
          "test": (dt.datetime(2026, 11, 12, 3), dt.datetime(2026, 12, 20), 19)}


def inits(split):
    t, end, step = SPLITS[split]
    out = []
    while t < end:
        out.append(t)
        t += dt.timedelta(hours=step)
    return out


def epoch(t):
    return int(t.replace(tzinfo=UTC).timestamp())


def stations():
    import json
    return json.load(open(os.path.join(os.path.dirname(__file__), "stations.json")))
