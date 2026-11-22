"""Regressions for review-only WCS geometry and area-normalized density."""

import unittest

import numpy as np

from ls_satsearch.tan_diagnostic import DISPLAY, STEP, X, Y, density, offsets, sky_grid


class TanDiagnosticTest(unittest.TestCase):
    def test_fixed_view_preserves_signed_offsets_at_ra_wrap_and_high_declination(self):
        for centre in ((359.99, 78.), (.01, -81.), (180., 0.)):
            ra, dec = sky_grid(centre, X, Y)
            actual = offsets(ra.ravel(), dec.ravel(), centre)
            np.testing.assert_allclose(actual, np.column_stack((X.ravel(), Y.ravel())), atol=1e-8)

    def test_half_plane_mask_does_not_create_a_density_ridge(self):
        # One source per usable pixel gives the same density everywhere it is measured.
        valid = X > 0
        points = np.column_stack((X[valid], Y[valid]))
        fitted, _ = density(points, valid)
        self.assertFalse(np.isfinite(fitted[DISPLAY & ~valid]).any())
        self.assertFalse(np.isfinite(fitted[DISPLAY & (X == STEP/2)]).any())
        stable = DISPLAY & np.isfinite(fitted)
        self.assertTrue(stable.any())
        np.testing.assert_allclose(fitted[stable], 1/STEP**2)
