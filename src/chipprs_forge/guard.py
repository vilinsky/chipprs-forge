"""Split integrity and fail-closed locked-test access control."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .canonical import load_json, sha256_file, sha256_object, write_canonical_json
from .schemas import GenotypeMatrix, SchemaError


SPLIT_SCHEMA = "chipprs-forge.split-manifest.v1"
TOKEN_SCHEMA = "chipprs-forge.freeze-token.v1"
REQUIRED_PARTITIONS = ("reference", "train", "validation", "locked_test")


class LockedTestAccessError(PermissionError):
    """Raised before any locked-test file is opened when authorization fails."""


def validate_split_manifest(manifest: dict[str, Any]) -> None:
    if manifest.get("schema_version") != SPLIT_SCHEMA:
        raise SchemaError("split manifest: unsupported schema_version")
    partitions = manifest.get("partitions")
    if not isinstance(partitions, dict) or set(partitions) != set(REQUIRED_PARTITIONS):
        raise SchemaError(f"split manifest: exactly these partitions are required: {REQUIRED_PARTITIONS}")
    sample_owner: dict[str, str] = {}
    family_owner: dict[str, str] = {}
    for role in REQUIRED_PARTITIONS:
        entries = partitions[role]
        if not isinstance(entries, list) or not entries:
            raise SchemaError(f"split manifest: partition {role} must be a non-empty list")
        for index, entry in enumerate(entries):
            if not isinstance(entry, dict):
                raise SchemaError(f"split manifest: {role}[{index}] must be an object")
            sample_id = str(entry.get("sample_id", "")).strip()
            family_id = str(entry.get("family_id", "")).strip()
            if not sample_id or not family_id:
                raise SchemaError(f"split manifest: {role}[{index}] requires sample_id and family_id")
            if sample_id in sample_owner:
                raise SchemaError(f"split manifest: sample {sample_id} reused in {sample_owner[sample_id]} and {role}")
            if family_id in family_owner and family_owner[family_id] != role:
                raise SchemaError(f"split manifest: family {family_id} crosses {family_owner[family_id]} and {role}")
            sample_owner[sample_id] = role
            family_owner[family_id] = role


def validate_matrix_partition(matrix: GenotypeMatrix, manifest: dict[str, Any], role: str) -> None:
    validate_split_manifest(manifest)
    if role not in REQUIRED_PARTITIONS:
        raise SchemaError(f"unknown split role {role}")
    expected = {(str(item["sample_id"]), str(item["family_id"])) for item in manifest["partitions"][role]}
    actual = {(sample.sample_id, sample.family_id) for sample in matrix.samples}
    if actual != expected:
        raise SchemaError(
            f"{role} matrix membership differs from frozen split: "
            f"missing={sorted(expected - actual)}, extra={sorted(actual - expected)}"
        )


def create_freeze_token(
    model_path: str | Path,
    validation_report_path: str | Path,
    split_manifest_path: str | Path,
    protocol_path: str | Path,
    output_path: str | Path,
) -> dict[str, Any]:
    manifest = load_json(split_manifest_path)
    validate_split_manifest(manifest)
    model = load_json(model_path)
    report = load_json(validation_report_path)
    if report.get("model_content_sha256") != model.get("content_sha256"):
        raise SchemaError("freeze: validation report does not bind the model content hash")
    if report.get("sparse_threshold_gate_pass") is not True:
        raise SchemaError("freeze: sparse 2%-threshold gate is blocked or missing")
    core = {
        "schema_version": TOKEN_SCHEMA,
        "model_sha256": sha256_file(model_path),
        "validation_report_sha256": sha256_file(validation_report_path),
        "split_manifest_sha256": sha256_file(split_manifest_path),
        "protocol_sha256": sha256_file(protocol_path),
        "locked_test_membership_sha256": sha256_object(manifest["partitions"]["locked_test"]),
        "model_content_sha256": model.get("content_sha256"),
        "scientific_scope": "synthetic-development-only-under-CRITIC-PERMIT-v3.0",
    }
    token = {**core, "freeze_token_id": sha256_object(core)}
    write_canonical_json(output_path, token)
    return token


def verify_freeze_token(
    token_path: str | Path,
    model_path: str | Path,
    validation_report_path: str | Path,
    split_manifest_path: str | Path,
    protocol_path: str | Path,
) -> dict[str, Any]:
    """Verify authorization using development files only.

    Callers must invoke this function before opening or stat-ing a locked-test
    genotype path. The CLI does so in a separate control-flow phase.
    """
    try:
        token = load_json(token_path)
    except (FileNotFoundError, OSError, ValueError) as error:
        raise LockedTestAccessError("locked-test access denied: valid freeze token is required") from error
    if token.get("schema_version") != TOKEN_SCHEMA:
        raise LockedTestAccessError("locked-test access denied: unsupported freeze token")
    manifest = load_json(split_manifest_path)
    validate_split_manifest(manifest)
    expected = {
        "model_sha256": sha256_file(model_path),
        "validation_report_sha256": sha256_file(validation_report_path),
        "split_manifest_sha256": sha256_file(split_manifest_path),
        "protocol_sha256": sha256_file(protocol_path),
        "locked_test_membership_sha256": sha256_object(manifest["partitions"]["locked_test"]),
    }
    for key, value in expected.items():
        if token.get(key) != value:
            raise LockedTestAccessError(f"locked-test access denied: freeze token mismatch for {key}")
    core = {key: value for key, value in token.items() if key != "freeze_token_id"}
    if token.get("freeze_token_id") != sha256_object(core):
        raise LockedTestAccessError("locked-test access denied: freeze token integrity failure")
    return token
