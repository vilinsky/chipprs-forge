"""Command-line interface for development, freezing, and guarded evaluation."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Any, Sequence

from .canonical import load_json, sha256_file, write_canonical_json
from .compiler import compile_score, score_array_matrix, truth_score
from .guard import create_freeze_token
from .io import (
    load_array,
    load_config,
    load_development_matrix,
    load_locked_matrix,
    load_pgs,
)
from .metrics import ancestry_metrics, score_metrics
from .synthetic import generate_synthetic_bundle


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="chipprs-forge")
    subparsers = parser.add_subparsers(dest="command", required=True)

    generate = subparsers.add_parser("generate-synthetic", help="write deterministic synthetic fixtures")
    generate.add_argument("--config", required=True)
    generate.add_argument("--output-dir", required=True)

    compile_parser = subparsers.add_parser("compile", help="fit and validate an array-native score")
    compile_parser.add_argument("--pgs", required=True)
    compile_parser.add_argument("--array", required=True)
    compile_parser.add_argument("--reference-array", required=True)
    compile_parser.add_argument("--reference-pgs", required=True)
    compile_parser.add_argument("--train-array", required=True)
    compile_parser.add_argument("--train-pgs", required=True)
    compile_parser.add_argument("--validation-array", required=True)
    compile_parser.add_argument("--validation-pgs", required=True)
    compile_parser.add_argument("--split-manifest", required=True)
    compile_parser.add_argument("--config", required=True)
    compile_parser.add_argument("--model-output", required=True)
    compile_parser.add_argument("--report-output", required=True)

    freeze = subparsers.add_parser("freeze", help="bind model, validation, split, and protocol")
    freeze.add_argument("--model", required=True)
    freeze.add_argument("--validation-report", required=True)
    freeze.add_argument("--split-manifest", required=True)
    freeze.add_argument("--protocol", required=True)
    freeze.add_argument("--output", required=True)

    evaluate = subparsers.add_parser("evaluate-locked", help="evaluate only after freeze-token verification")
    evaluate.add_argument("--model", required=True)
    evaluate.add_argument("--validation-report", required=True)
    evaluate.add_argument("--split-manifest", required=True)
    evaluate.add_argument("--protocol", required=True)
    evaluate.add_argument("--freeze-token", required=True)
    evaluate.add_argument("--pgs", required=True)
    evaluate.add_argument("--locked-array", required=True)
    evaluate.add_argument("--locked-pgs", required=True)
    evaluate.add_argument("--output", required=True)
    return parser


def _compile(arguments: argparse.Namespace) -> None:
    manifest = load_json(arguments.split_manifest)
    pgs = load_pgs(arguments.pgs)
    array = load_array(arguments.array)
    reference_array = load_development_matrix(arguments.reference_array, manifest, "reference")
    reference_pgs = load_development_matrix(arguments.reference_pgs, manifest, "reference")
    train_array = load_development_matrix(arguments.train_array, manifest, "train")
    train_pgs = load_development_matrix(arguments.train_pgs, manifest, "train")
    validation_array = load_development_matrix(arguments.validation_array, manifest, "validation")
    validation_pgs = load_development_matrix(arguments.validation_pgs, manifest, "validation")
    paths = {
        "pgs": arguments.pgs,
        "array": arguments.array,
        "reference_array": arguments.reference_array,
        "reference_pgs": arguments.reference_pgs,
        "train_array": arguments.train_array,
        "train_pgs": arguments.train_pgs,
        "validation_array": arguments.validation_array,
        "validation_pgs": arguments.validation_pgs,
        "split_manifest": arguments.split_manifest,
        "config": arguments.config,
    }
    provenance = {name: sha256_file(path) for name, path in paths.items()}
    model, report = compile_score(
        pgs,
        array,
        reference_array,
        reference_pgs,
        train_array,
        train_pgs,
        validation_array,
        validation_pgs,
        load_config(arguments.config),
        provenance,
    )
    write_canonical_json(arguments.model_output, model)
    write_canonical_json(arguments.report_output, report)


def _evaluate_locked(arguments: argparse.Namespace) -> None:
    # Fail-closed invariant: both locked paths remain untouched until the first
    # load_locked_matrix call has verified the freeze token against development
    # artifacts. The guard itself never receives a locked path.
    locked_array = load_locked_matrix(
        arguments.locked_array,
        token_path=arguments.freeze_token,
        model_path=arguments.model,
        validation_report_path=arguments.validation_report,
        split_manifest_path=arguments.split_manifest,
        protocol_path=arguments.protocol,
    )
    locked_pgs = load_locked_matrix(
        arguments.locked_pgs,
        token_path=arguments.freeze_token,
        model_path=arguments.model,
        validation_report_path=arguments.validation_report,
        split_manifest_path=arguments.split_manifest,
        protocol_path=arguments.protocol,
    )
    pgs = load_pgs(arguments.pgs)
    model = load_json(arguments.model)
    truth = truth_score(pgs, locked_pgs)
    sparse = score_array_matrix(model, locked_array, "sparse")
    dense = score_array_matrix(model, locked_array, "dense")
    ancestries = [sample.ancestry for sample in locked_array.samples]
    per_ancestry = {
        "dense_score_transfer": ancestry_metrics(truth, dense, ancestries),
        "sparse_compiler": ancestry_metrics(truth, sparse, ancestries),
    }
    report: dict[str, Any] = {
        "schema_version": "chipprs-forge.locked-test-report.v1",
        "freeze_token_sha256": sha256_file(arguments.freeze_token),
        "model_sha256": sha256_file(arguments.model),
        "metrics": {
            "dense_score_transfer": score_metrics(truth, dense),
            "sparse_compiler": score_metrics(truth, sparse),
        },
        "ancestry_metrics": per_ancestry,
        "worst_ancestry_nmse": {
            method: max((values["nmse"] for values in groups.values()), default=None)
            for method, groups in per_ancestry.items()
        },
        "scientific_claim_status": "SYNTHETIC_ONLY_NO_REAL_DATA_CLAIM",
    }
    write_canonical_json(arguments.output, report)


def main(argv: Sequence[str] | None = None) -> int:
    arguments = _parser().parse_args(argv)
    try:
        if arguments.command == "generate-synthetic":
            generate_synthetic_bundle(load_json(arguments.config), arguments.output_dir)
        elif arguments.command == "compile":
            _compile(arguments)
        elif arguments.command == "freeze":
            create_freeze_token(
                arguments.model,
                arguments.validation_report,
                arguments.split_manifest,
                arguments.protocol,
                arguments.output,
            )
        elif arguments.command == "evaluate-locked":
            _evaluate_locked(arguments)
        else:  # pragma: no cover - argparse enforces the command set.
            raise AssertionError("unreachable command")
    except Exception as error:
        print(f"chipprs-forge: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
