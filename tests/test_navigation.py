import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "JupyterNotebook"))
from functions import ell2utm, initialization, position_update, refell, Rotmat2Euler, vec2skewmat


class NavigationChecks(unittest.TestCase):
    def test_skew_matrix_matches_cross_product(self):
        a = np.array([1., 2., 3.])
        b = np.array([4., -1., 2.])
        np.testing.assert_allclose(vec2skewmat(a) @ b, np.cross(a, b))

    def test_identity_attitude_and_stationary_position(self):
        np.testing.assert_allclose(Rotmat2Euler(np.eye(3)), [0., 0., 0.])
        ellipsoid = SimpleNamespace(a=6378137., e=0.0818191910428)
        result = position_update(0.5, 0.2, 100., np.zeros(3), np.zeros(3), ellipsoid, 0.01)
        np.testing.assert_allclose(result, [0.5, 0.2, 100.])

    def test_utm_central_meridian_and_southern_false_northing(self):
        lat = np.deg2rad(np.array([0., 20., -20.]))
        lon = np.deg2rad(np.array([9., 9., 9.]))
        north, east = ell2utm(lon, lat, np.full(3, 32))
        np.testing.assert_allclose(east, 500000., atol=1e-6)
        self.assertAlmostEqual(float(north[0]), 0.)
        self.assertAlmostEqual(float(north[1] + north[2]), 10000000., places=5)
        wrapped = ell2utm(lon + 2 * np.pi, lat, np.full(3, 32))
        np.testing.assert_allclose(wrapped, (north, east), atol=1e-6)

    def test_unsupported_ellipsoid_and_empty_initialization(self):
        with self.assertRaises(ValueError):
            refell("unknown")
        with self.assertRaises(ValueError):
            initialization(SimpleNamespace(imutime=np.array([]), gpstime=np.array([])), [0, 1])


if __name__ == "__main__":
    unittest.main()
