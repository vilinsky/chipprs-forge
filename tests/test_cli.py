from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from chipprs_forge.canonical import load_json
from chipprs_forge.cli import main

from .helpers import ROOT


class CliIntegrationTests(unittest.TestCase):
    def test_synthetic_compile_freeze_and_locked_evaluate(self):
        with tempfile.TemporaryDirectory() as temporary:
            directory = Path(temporary)
            data = directory / "data"
            self.assertEqual(
                main(["generate-synthetic", "--config", str(ROOT / "configs" / "synthetic.json"), "--output-dir", str(data)]),
                0,
            )
            model = directory / "model.json"
            report = directory / "validation.json"
            compile_arguments = [
                "compile", "--pgs", str(data / "pgs.json"), "--array", str(data / "array.json"),
                "--reference-array", str(data / "reference-array.json"), "--reference-pgs", str(data / "reference-pgs.json"),
                "--train-array", str(data / "train-array.json"), "--train-pgs", str(data / "train-pgs.json"),
                "--validation-array", str(data / "validation-array.json"), "--validation-pgs", str(data / "validation-pgs.json"),
                "--split-manifest", str(data / "split-manifest.json"), "--config", str(ROOT / "configs" / "compiler.json"),
                "--model-output", str(model), "--report-output", str(report),
            ]
            self.assertEqual(main(compile_arguments), 0)
            token = directory / "freeze.json"
            self.assertEqual(
                main([
                    "freeze", "--model", str(model), "--validation-report", str(report),
                    "--split-manifest", str(data / "split-manifest.json"),
                    "--protocol", str(ROOT / "docs" / "preregistered-protocol-v1.md"), "--output", str(token),
                ]),
                0,
            )
            locked_report = directory / "locked-report.json"
            self.assertEqual(
                main([
                    "evaluate-locked", "--model", str(model), "--validation-report", str(report),
                    "--split-manifest", str(data / "split-manifest.json"),
                    "--protocol", str(ROOT / "docs" / "preregistered-protocol-v1.md"),
                    "--freeze-token", str(token), "--pgs", str(data / "pgs.json"),
                    "--locked-array", str(data / "locked_test-array.json"),
                    "--locked-pgs", str(data / "locked_test-pgs.json"), "--output", str(locked_report),
                ]),
                0,
            )
            self.assertEqual(load_json(locked_report)["scientific_claim_status"], "SYNTHETIC_ONLY_NO_REAL_DATA_CLAIM")


if __name__ == "__main__":
    unittest.main()
