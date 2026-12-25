"""Synthetic-file geometry check for the FY-4B reader and the Himawari/GOES view vectors."""
import tempfile

import h5py
import numpy as np

from satfusion_pipeline import fy4b
from satfusion_pipeline.geo import view_angles


def test_subsatellite_point_and_axes():
    n = 2748
    row, col = np.indices((n, n))
    with tempfile.NamedTemporaryFile(suffix=".h5") as t:
        for name, arr in (("col", col), ("row", row)):
            with h5py.File(t.name, "w") as f:
                f["Data/NOMChannel13"] = arr.astype(np.uint16)
                f["Calibration/CALChannel13"] = np.arange(4096, dtype=np.float32)
            d = fy4b.load(t.name)
            centre = d.sample(np.array([0.0]), np.array([105.0]))[0]
            assert abs(centre - 1373.5) < 0.6, (name, centre)
            north = d.sample(np.array([30.0]), np.array([105.0]))[0]
            east = d.sample(np.array([0.0]), np.array([135.0]))[0]
            if name == "col":
                assert east > 1700 and abs(north - 1373.5) < 0.6
            else:
                assert north < 1100 and abs(east - 1373.5) < 0.6


def test_parallax_direction():
    # a high cloud must appear displaced away from the sub-satellite point
    x0 = np.arctan2(*view_angles(0.0, 180.0, 0.0, 140.7)[1::-1])
    x1 = np.arctan2(*view_angles(0.0, 180.0, 15.0, 140.7)[1::-1])
    assert x1 > x0
    x0 = np.arctan2(*view_angles(0.0, 180.0, 0.0, -137.0)[1::-1])
    x1 = np.arctan2(*view_angles(0.0, 180.0, 15.0, -137.0)[1::-1])
    assert x1 < x0


if __name__ == "__main__":
    test_subsatellite_point_and_axes()
    test_parallax_direction()
    print("geometry tests passed")
