from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from chipprs_forge.compiler import _screen_candidates, attach_external_comparator, score_array_matrix, truth_score
from chipprs_forge.io import load_matrix, load_pgs

from .helpers import build_bundle


class CompilerTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        cls.directory = Path(cls.temporary.name)
        cls.paths, cls.model, cls.report, cls.model_path, cls.report_path = build_bundle(cls.directory)

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_sparse_is_within_two_percent_of_dense_on_validation(self):
        dense = self.report["metrics"]["dense_score_transfer"]["nmse"]
        sparse = self.report["metrics"]["sparse_compiler"]["nmse"]
        self.assertLessEqual(sparse, dense * 1.02 + 1e-10)

    def test_sparse_improves_overlap(self):
        overlap = self.report["metrics"]["overlap_only"]["nmse"]
        sparse = self.report["metrics"]["sparse_compiler"]["nmse"]
        self.assertLess(sparse, overlap * 0.1)

    def test_minimal_support_gate_passes_synthetic_fixture(self):
        self.assertTrue(self.report["support_fraction_gate_pass"])
        self.assertLessEqual(self.model["support_fraction"], 0.25)

    def test_model_hash_is_bound_into_report(self):
        self.assertEqual(self.model["content_sha256"], self.report["model_content_sha256"])

    def test_model_scores_without_pgs_genotypes(self):
        matrix = load_matrix(self.paths["validation_array"])
        scores = score_array_matrix(self.model, matrix)
        self.assertEqual(len(scores), len(matrix.samples))

    def test_external_pgs_impute_comparator_interface(self):
        pgs = load_pgs(self.paths["pgs"])
        matrix = load_matrix(self.paths["validation_pgs"])
        truth = truth_score(pgs, matrix)
        updated = attach_external_comparator(self.report, "PGS-impute", truth, truth)
        self.assertEqual(updated["metrics"]["PGS-impute"]["nmse"], 0.0)
        self.assertNotEqual(updated["content_sha256"], self.report["content_sha256"])

    def test_scientific_gate_is_not_claimed(self):
        self.assertEqual(self.report["scientific_gate_status"], "NOT_EVALUATED_SYNTHETIC_ONLY")

    def test_worst_ancestry_metric_is_explicit(self):
        groups = self.report["ancestry_metrics"]["sparse_compiler"]
        expected = max(group["nmse"] for group in groups.values())
        self.assertEqual(self.report["worst_ancestry_nmse"]["sparse_compiler"], expected)

    def test_screening_and_support_accounting_are_explicit(self):
        self.assertGreaterEqual(
            self.report["candidate_count_before_screening"],
            self.report["candidate_count_after_screening"],
        )
        self.assertLessEqual(
            self.report["sparse_learned_support_size"],
            self.report["dense_learned_support_size"],
        )
        self.assertTrue(self.report["sparse_threshold_gate_pass"])
        for block in self.model["blocks"]:
            if block["status"] == "compiled":
                self.assertFalse(block["fit_only_standardization"]["validation_used"])

    def test_candidate_screening_uses_stable_variant_id_tie_break(self):
        indices, audit = _screen_candidates(
            [[0.0, 0.0, 0.0], [1.0, 1.0, 1.0], [2.0, 2.0, 2.0]],
            [0.0, 1.0, 2.0],
            ["v3", "v1", "v2"],
            2,
        )
        self.assertEqual(indices, [1, 2])
        self.assertEqual([item["variant_id"] for item in audit], ["v1", "v2"])

    def test_source_pgs_intercept_shifts_truth_score(self):
        payload = load_pgs(self.paths["pgs"]).to_dict()
        payload["intercept"] = 3.25
        pgs = type(load_pgs(self.paths["pgs"])).from_dict(payload)
        matrix = load_matrix(self.paths["validation_pgs"])
        shifted = truth_score(pgs, matrix)
        baseline = truth_score(load_pgs(self.paths["pgs"]), matrix)
        self.assertTrue(all(abs(left - right - 3.25) < 1e-12 for left, right in zip(shifted, baseline)))


if __name__ == "__main__":
    unittest.main()
