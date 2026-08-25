from __future__ import annotations

import copy
import unittest

from chipprs_forge.schemas import (
    ArrayManifest,
    CompileConfig,
    GenotypeMatrix,
    PGSDefinition,
    SchemaError,
    Variant,
    validate_variant_match,
)


class SchemaTests(unittest.TestCase):
    def test_rejects_non_dna_allele(self):
        with self.assertRaisesRegex(SchemaError, "A/C/G/T"):
            Variant.from_dict(
                {"variant_id": "v", "chromosome": "1", "position": 1, "allele0": "A", "allele1": "I", "block_id": "b"},
                "test",
            )

    def test_rejects_duplicate_pgs_ids(self):
        variant = {
            "variant_id": "v1", "chromosome": "1", "position": 1,
            "other_allele": "A", "effect_allele": "C", "effect_weight": 0.1, "block_id": "b",
        }
        with self.assertRaisesRegex(SchemaError, "duplicate"):
            PGSDefinition.from_dict(
                {"schema_version": "chipprs-forge.pgs.v1", "pgs_id": "p", "build": "GRCh38", "variants": [variant, copy.deepcopy(variant)]}
            )

    def test_rejects_nonfinite_pgs_intercept(self):
        variant = {
            "variant_id": "v1", "chromosome": "1", "position": 1,
            "other_allele": "A", "effect_allele": "C", "effect_weight": 0.1, "block_id": "b",
        }
        with self.assertRaisesRegex(SchemaError, "intercept must be finite"):
            PGSDefinition.from_dict(
                {
                    "schema_version": "chipprs-forge.pgs.v1",
                    "pgs_id": "p",
                    "build": "GRCh38",
                    "intercept": float("nan"),
                    "variants": [variant],
                }
            )

    def test_rejects_ambiguous_pair_when_requested(self):
        left = Variant("v", "1", 1, "A", "T", "b")
        with self.assertRaisesRegex(SchemaError, "ambiguous"):
            validate_variant_match(left, left, "test", reject_ambiguous=True)

    def test_rejects_position_mismatch(self):
        left = Variant("v", "1", 1, "A", "C", "b")
        right = Variant("v", "1", 2, "A", "C", "b")
        with self.assertRaisesRegex(SchemaError, "position"):
            validate_variant_match(left, right, "test")

    def test_rejects_bad_dosage_shape(self):
        with self.assertRaisesRegex(SchemaError, "width"):
            GenotypeMatrix.from_dict(
                {
                    "schema_version": "chipprs-forge.genotype-matrix.v1",
                    "build": "GRCh38",
                    "samples": [{"sample_id": "s", "family_id": "f", "ancestry": "EUR"}],
                    "variants": [{"variant_id": "v", "chromosome": "1", "position": 1, "allele0": "A", "allele1": "C", "block_id": "b"}],
                    "dosages": [[]],
                }
            )

    def test_config_rejects_nonpositive_alpha(self):
        with self.assertRaisesRegex(SchemaError, "ridge_alphas"):
            CompileConfig.from_dict({"ridge_alphas": [0]})

    def test_config_rejects_sparse_support_above_candidate_cap(self):
        with self.assertRaisesRegex(SchemaError, "invalid tolerance/support"):
            CompileConfig.from_dict({"max_candidates_per_block": 8, "max_sparse_support": 9})

    def test_array_requires_schema_version(self):
        with self.assertRaisesRegex(SchemaError, "schema_version"):
            ArrayManifest.from_dict({"variants": []})


if __name__ == "__main__":
    unittest.main()
