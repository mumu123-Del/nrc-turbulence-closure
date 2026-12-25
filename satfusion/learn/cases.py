"""Frozen case lists (committed with PREREGISTRATION.md before any run)."""
import datetime as dt

LON = (170.0, 190.0)
BANDS_LAT = {"S": (-40.0, -15.0), "T": (-15.0, 15.0), "N": (15.0, 40.0)}
EASIA = ((15.0, 45.0), (110.0, 150.0))


def _t(month, day, hour):
    return dt.datetime(2026, month, day, hour)


# 36 training scenes: every ~37 h-step through the diurnal cycle, cycling the three boxes
TRAIN = [(_t(10, 1, 0) + dt.timedelta(hours=37 * i + (i % 4) * 5), "STN"[i % 3]) for i in range(36)]
TRAIN = [(t.replace(hour=(i * 6 + 6 * (i // 4)) % 24), b) for i, (t, b) in enumerate(TRAIN)]
VAL = [(_t(11, 26, 3), "S"), (_t(11, 27, 9), "T"), (_t(11, 28, 15), "N"), (_t(11, 30, 21), "T")]
TEST = [(_t(12, 3, 0), "S"), (_t(12, 4, 6), "T"), (_t(12, 7, 12), "N"),
        (_t(12, 12, 18), "S"), (_t(12, 13, 0), "T"), (_t(12, 17, 6), "N"),
        (_t(12, 19, 12), "S"), (_t(12, 22, 18), "T"), (_t(12, 23, 3), "N")]
VIIRS_CAL = [dt.date(2026, 11, d) for d in (3, 8, 13, 18, 23)]
VIIRS_TEST = [dt.date(2026, 12, d) for d in (2, 4, 6, 9, 11, 14, 16, 21)]
NOW_TRAIN = [_t(10, 2, 2) + dt.timedelta(hours=61 * i) for i in range(20)]   # East Asia
NOW_TEST = [_t(12, 3, 4), _t(12, 6, 10), _t(12, 10, 16), _t(12, 14, 22), _t(12, 18, 4), _t(12, 22, 10)]
AERO_TRAIN = [dt.date(2026, 9, 1) + dt.timedelta(days=2 * i) for i in range(45)]   # 09-01 … 11-28
AERO_TEST = [dt.date(2026, 12, d) for d in range(1, 24, 2)]
