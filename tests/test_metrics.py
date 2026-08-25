from __future__ import annotations

import unittest

from chipprs_forge.metrics import calibration, nmse, ranks, score_metrics, spearman


class MetricsTests(unittest.TestCase):
    def test_identity_metrics(self):
        values = [0.0, 1.0, 2.0, 3.0]
        metrics = score_metrics(values, values)
        self.assertEqual(metrics["nmse"], 0.0)
        self.assertAlmostEqual(metrics["pearson"], 1.0)
        self.assertAlmostEqual(metrics["calibration_slope"], 1.0)
        self.assertEqual(metrics["top_10pct_reclassification"], 0.0)

    def test_nmse_is_variance_normalized(self):
        self.assertAlmostEqual(nmse([0.0, 2.0], [1.0, 1.0]), 1.0)

    def test_tied_ranks_are_averaged(self):
        self.assertEqual(ranks([3.0, 1.0, 1.0]), [3.0, 1.5, 1.5])

    def test_spearman_reverse_order(self):
        self.assertAlmostEqual(spearman([1, 2, 3], [3, 2, 1]), -1.0)

    def test_calibration_direction(self):
        intercept, slope = calibration([2, 4, 6], [1, 2, 3])
        self.assertAlmostEqual(intercept, 0.0)
        self.assertAlmostEqual(slope, 2.0)


if __name__ == "__main__":
    unittest.main()

