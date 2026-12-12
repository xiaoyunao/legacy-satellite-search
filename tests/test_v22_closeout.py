"""Regression checks for common support and count-independent control depth."""
import unittest

import numpy as np

from ls_satsearch.paper_diagnostic import smooth_density
from scripts.v22_controls import match


class CloseoutTest(unittest.TestCase):
    def test_empty_sky_counts_and_nonoverlap(self):
        area = np.ones((200, 200), dtype=bool)
        depth = np.full((2, *area.shape), 23.)
        def compare():
            return match(np.empty((0, 6)), np.empty(0, bool), np.zeros(2), .5,
                         None, area, depth, -10., .1, old=True)
        result = compare()
        self.assertGreater(result['n'], 4)
        self.assertEqual(result['empty'], result['n'])
        self.assertEqual(result['star_rule_lost'], result['n'])
        self.assertEqual(result['legacy'], [])
        self.assertEqual(result['median'], 0.)
        centers = [a['xy'] for a in result['apertures']] + [np.zeros(2)]
        for i, c in enumerate(centers):
            for other in centers[:i]:
                self.assertGreaterEqual(np.linalg.norm(c - other), 2.1 * .75)
        depth[1] = 0.
        self.assertEqual(compare()['n'], 0)

    def test_kernel_support_only_changes_the_display(self):
        area = np.ones((41, 41))
        area[20, 20] = 0.
        area[:10, :] = 0.
        count = 2. * area
        original = smooth_density(count, area, 2., 1.)
        shown = smooth_density(count, area, 2., 1., kernel_only=True)
        self.assertTrue(np.isnan(original[20, 20]))
        self.assertAlmostEqual(shown[20, 20], 2.)
        self.assertTrue(np.isnan(shown[4, 20]))
        np.testing.assert_equal(count, 2. * area)
        empty = smooth_density(count * 0., area, 2., 1., kernel_only=True)
        self.assertEqual(empty[21, 21], 0.)
