"""Tests for cloud-top interpolation in liquid-water columns."""

import itertools
import unittest

import numpy as np
from wrf import ctt


class TestCloudTopTemperature(unittest.TestCase):
    def test_optical_depth_threshold(self):
        levels = np.array([1000, 850, 700, 550, 400], dtype=float)
        pressure = np.broadcast_to(levels[:, None, None], (5, 2, 3)).copy()
        temperature = 260.0 + 0.04 * pressure
        vapor = np.zeros_like(pressure)
        height = np.zeros_like(pressure)
        terrain = np.zeros((2, 3))

        thresholds = (0.25, 0.75, 1.0, 1.2)
        cases = itertools.product(thresholds, (False, True), (False, True))
        for threshold, fill, has_cloud in cases:
            with self.subTest(threshold=threshold, fill=fill, has_cloud=has_cloud):
                cloud = np.full_like(pressure, 0.018 if has_cloud else 0.0)
                result = ctt(
                    pressure, temperature, vapor, cloud, height, terrain,
                    opt_thresh=threshold, fill_nocloud=fill, meta=False,
                )

                self.assertEqual(result.shape, (2, 3))
                if has_cloud:
                    # Optical depth starts at 475 hPa in this column and
                    # increases by 0.145 * 0.018 * 100 / 9.81 per hPa.
                    slope = 0.145 * 0.018 * 100.0 / 9.81
                    top_pressure = 475.0 + threshold / slope
                    expected = 260.0 + 0.04 * top_pressure - 273.15
                    np.testing.assert_allclose(result, expected, atol=1e-10, rtol=0)
                elif fill:
                    self.assertTrue(np.ma.getmaskarray(result).all())
                else:
                    np.testing.assert_allclose(result, 26.85, atol=1e-10, rtol=0)
