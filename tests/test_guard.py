from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

from chipprs_forge.canonical import load_json, write_canonical_json
from chipprs_forge.guard import (
    LockedTestAccessError,
    create_freeze_token,
    validate_split_manifest,
    verify_freeze_token,
)
from chipprs_forge.io import load_locked_matrix
from chipprs_forge.schemas import SchemaError

from .helpers import ROOT, build_bundle


class GuardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temporary = tempfile.TemporaryDirectory()
        cls.directory = Path(cls.temporary.name)
        cls.paths, cls.model, cls.report, cls.model_path, cls.report_path = build_bundle(cls.directory)
        cls.protocol_path = ROOT / "docs" / "preregistered-protocol-v1.1.md"

    @classmethod
    def tearDownClass(cls):
        cls.temporary.cleanup()

    def test_family_overlap_is_rejected(self):
        manifest = load_json(self.paths["split_manifest"])
        manifest["partitions"]["locked_test"][0]["family_id"] = manifest["partitions"]["train"][0]["family_id"]
        with self.assertRaisesRegex(SchemaError, "family"):
            validate_split_manifest(manifest)

    def test_locked_path_is_not_touched_before_token_verification(self):
        missing_locked = self.directory / "does-not-exist-locked.json"
        missing_token = self.directory / "does-not-exist-token.json"
        with self.assertRaises(LockedTestAccessError):
            load_locked_matrix(
                missing_locked,
                token_path=missing_token,
                model_path=self.model_path,
                validation_report_path=self.report_path,
                split_manifest_path=self.paths["split_manifest"],
                protocol_path=self.protocol_path,
            )

    def test_valid_token_allows_locked_matrix(self):
        token_path = self.directory / "freeze-token.json"
        create_freeze_token(
            self.model_path,
            self.report_path,
            self.paths["split_manifest"],
            self.protocol_path,
            token_path,
        )
        matrix = load_locked_matrix(
            self.paths["locked_test_array"],
            token_path=token_path,
            model_path=self.model_path,
            validation_report_path=self.report_path,
            split_manifest_path=self.paths["split_manifest"],
            protocol_path=self.protocol_path,
        )
        self.assertGreater(len(matrix.samples), 0)

    def test_token_fails_after_model_change(self):
        token_path = self.directory / "change-token.json"
        create_freeze_token(
            self.model_path,
            self.report_path,
            self.paths["split_manifest"],
            self.protocol_path,
            token_path,
        )
        changed_model = self.directory / "changed-model.json"
        changed_model.write_text(self.model_path.read_text(encoding="utf-8") + " ", encoding="utf-8")
        with self.assertRaisesRegex(LockedTestAccessError, "model_sha256"):
            verify_freeze_token(
                token_path,
                changed_model,
                self.report_path,
                self.paths["split_manifest"],
                self.protocol_path,
            )

    def test_token_integrity_is_checked(self):
        token_path = self.directory / "tamper-token.json"
        create_freeze_token(
            self.model_path,
            self.report_path,
            self.paths["split_manifest"],
            self.protocol_path,
            token_path,
        )
        token = json.loads(token_path.read_text(encoding="utf-8"))
        token["scientific_scope"] = "tampered"
        write_canonical_json(token_path, token)
        with self.assertRaisesRegex(LockedTestAccessError, "integrity"):
            verify_freeze_token(
                token_path,
                self.model_path,
                self.report_path,
                self.paths["split_manifest"],
                self.protocol_path,
            )

    def test_freeze_refuses_failed_sparse_threshold(self):
        blocked_report = self.directory / "blocked-threshold-report.json"
        report = load_json(self.report_path)
        report["sparse_threshold_gate_pass"] = False
        write_canonical_json(blocked_report, report)
        with self.assertRaisesRegex(SchemaError, "2%-threshold"):
            create_freeze_token(
                self.model_path,
                blocked_report,
                self.paths["split_manifest"],
                self.protocol_path,
                self.directory / "never-token.json",
            )


if __name__ == "__main__":
    unittest.main()
