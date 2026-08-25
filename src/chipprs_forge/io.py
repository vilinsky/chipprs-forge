"""JSON I/O with an explicit guarded path for locked-test data."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .canonical import load_json
from .guard import validate_matrix_partition, verify_freeze_token
from .schemas import ArrayManifest, CompileConfig, GenotypeMatrix, PGSDefinition


def load_pgs(path: str | Path) -> PGSDefinition:
    return PGSDefinition.from_dict(load_json(path))


def load_array(path: str | Path) -> ArrayManifest:
    return ArrayManifest.from_dict(load_json(path))


def load_matrix(path: str | Path) -> GenotypeMatrix:
    return GenotypeMatrix.from_dict(load_json(path))


def load_config(path: str | Path) -> CompileConfig:
    return CompileConfig.from_dict(load_json(path))


def load_development_matrix(
    path: str | Path,
    split_manifest: dict[str, Any],
    role: str,
) -> GenotypeMatrix:
    if role == "locked_test":
        raise PermissionError("use load_locked_matrix for locked_test")
    matrix = load_matrix(path)
    validate_matrix_partition(matrix, split_manifest, role)
    return matrix


def load_locked_matrix(
    path: str | Path,
    *,
    token_path: str | Path,
    model_path: str | Path,
    validation_report_path: str | Path,
    split_manifest_path: str | Path,
    protocol_path: str | Path,
) -> GenotypeMatrix:
    # This is deliberately ordered: no operation touches ``path`` until the
    # token and all development artifacts have passed verification.
    verify_freeze_token(
        token_path,
        model_path,
        validation_report_path,
        split_manifest_path,
        protocol_path,
    )
    manifest = load_json(split_manifest_path)
    matrix = load_matrix(path)
    validate_matrix_partition(matrix, manifest, "locked_test")
    return matrix

