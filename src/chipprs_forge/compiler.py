"""Blockwise dense-ridge and sparse score-level compiler."""

from __future__ import annotations

from math import fsum, isfinite, sqrt
from typing import Any, Iterable, Sequence

from .canonical import sha256_object
from .linalg import fit_ridge, mean, predict
from .metrics import ancestry_metrics, nmse, score_metrics
from .schemas import (
    ArrayManifest,
    CompileConfig,
    GenotypeMatrix,
    PGSDefinition,
    PGSVariant,
    SchemaError,
    Variant,
    as_variant,
    validate_builds,
    validate_matrix_surface,
    validate_same_samples,
    validate_variant_match,
)


MODEL_SCHEMA = "chipprs-forge.compiled-model.v1"
REPORT_SCHEMA = "chipprs-forge.validation-report.v1"


def _index_by_id(variants: Sequence[Variant]) -> dict[str, int]:
    return {variant.variant_id: index for index, variant in enumerate(variants)}


def _matrix_columns(matrix: GenotypeMatrix, variant_ids: Sequence[str]) -> list[list[float]]:
    indices = _index_by_id(matrix.variants)
    return [[row[indices[variant_id]] for variant_id in variant_ids] for row in matrix.dosages]


def _concat_rows(*matrices: Sequence[Sequence[float]]) -> list[list[float]]:
    output: list[list[float]] = []
    for matrix in matrices:
        output.extend([list(row) for row in matrix])
    return output


def _effect_dosage(matrix: GenotypeMatrix, variant: PGSVariant) -> list[float]:
    index_by_id = _index_by_id(matrix.variants)
    descriptor = matrix.variants[index_by_id[variant.variant_id]]
    validate_variant_match(as_variant(variant), descriptor, "PGS genotype orientation", reject_ambiguous=False)
    raw = [row[index_by_id[variant.variant_id]] for row in matrix.dosages]
    if descriptor.allele1 == variant.effect_allele:
        return raw
    if descriptor.allele0 == variant.effect_allele:
        return [2.0 - value for value in raw]
    raise SchemaError(f"PGS genotype orientation: effect allele absent for {variant.variant_id}")


def truth_score(pgs: PGSDefinition, matrix: GenotypeMatrix) -> list[float]:
    output = [pgs.intercept] * len(matrix.samples)
    for variant in pgs.variants:
        for index, dosage in enumerate(_effect_dosage(matrix, variant)):
            output[index] += variant.effect_weight * dosage
    return output


def _target_for_variants(matrix: GenotypeMatrix, variants: Sequence[PGSVariant]) -> list[float]:
    output = [0.0] * len(matrix.samples)
    for variant in variants:
        for index, dosage in enumerate(_effect_dosage(matrix, variant)):
            output[index] += variant.effect_weight * dosage
    return output


def _direct_coefficients(
    pgs: PGSDefinition,
    array: ArrayManifest,
) -> tuple[float, dict[str, float], set[str]]:
    array_by_id = {variant.variant_id: variant for variant in array.variants}
    intercept = pgs.intercept
    coefficients: dict[str, float] = {}
    direct_ids: set[str] = set()
    for variant in pgs.variants:
        descriptor = array_by_id.get(variant.variant_id)
        if descriptor is None:
            continue
        validate_variant_match(as_variant(variant), descriptor, "direct PGS/array match", reject_ambiguous=False)
        direct_ids.add(variant.variant_id)
        if descriptor.allele1 == variant.effect_allele:
            coefficients[variant.variant_id] = coefficients.get(variant.variant_id, 0.0) + variant.effect_weight
        else:
            coefficients[variant.variant_id] = coefficients.get(variant.variant_id, 0.0) - variant.effect_weight
            intercept += 2.0 * variant.effect_weight
    return intercept, coefficients, direct_ids


def _score_from_coefficients(
    matrix: GenotypeMatrix,
    intercept: float,
    coefficients: dict[str, float],
) -> list[float]:
    index_by_id = _index_by_id(matrix.variants)
    missing = sorted(set(coefficients) - set(index_by_id))
    if missing:
        raise SchemaError(f"scoring matrix lacks compiled variants: {missing}")
    return [
        intercept + fsum(row[index_by_id[variant_id]] * weight for variant_id, weight in coefficients.items())
        for row in matrix.dosages
    ]


def _fit_dense(
    train_x: Sequence[Sequence[float]],
    train_y: Sequence[float],
    validation_x: Sequence[Sequence[float]],
    validation_y: Sequence[float],
    config: CompileConfig,
) -> dict[str, Any]:
    candidates: list[dict[str, Any]] = []
    for alpha in config.ridge_alphas:
        intercept, coefficients = fit_ridge(train_x, train_y, alpha, numerical_tolerance=config.numerical_tolerance)
        validation_prediction = predict(validation_x, intercept, coefficients)
        candidates.append(
            {
                "alpha": alpha,
                "intercept": intercept,
                "coefficients": coefficients,
                "validation_nmse": nmse(validation_y, validation_prediction),
            }
        )
    return min(candidates, key=lambda item: (item["validation_nmse"], item["alpha"]))


def _screen_candidates(
    train_x: Sequence[Sequence[float]],
    train_y: Sequence[float],
    variant_ids: Sequence[str],
    limit: int,
) -> tuple[list[int], list[dict[str, Any]]]:
    """Rank candidates using reference/train only; never inspect validation.

    Absolute Pearson correlation with the missing-score target is used only as
    a deterministic computational screen. Ties are broken by variant ID.
    """
    y_mean = mean(train_y)
    y_ss = fsum((value - y_mean) ** 2 for value in train_y)
    ranked: list[tuple[float, str, int]] = []
    for index, variant_id in enumerate(variant_ids):
        values = [row[index] for row in train_x]
        x_mean = mean(values)
        x_ss = fsum((value - x_mean) ** 2 for value in values)
        numerator = fsum((x - x_mean) * (y - y_mean) for x, y in zip(values, train_y))
        correlation = abs(numerator / sqrt(x_ss * y_ss)) if x_ss > 0 and y_ss > 0 else 0.0
        ranked.append((correlation, variant_id, index))
    ranked.sort(key=lambda item: (-item[0], item[1]))
    retained = ranked[: min(limit, len(ranked))]
    return (
        [item[2] for item in retained],
        [
            {"variant_id": variant_id, "absolute_train_correlation": correlation, "screen_rank": rank + 1}
            for rank, (correlation, variant_id, _) in enumerate(retained)
        ],
    )


def _standardize_from_fit(
    fit_x: Sequence[Sequence[float]],
    validation_x: Sequence[Sequence[float]],
    tolerance: float,
) -> tuple[list[list[float]], list[list[float]], list[float], list[float]]:
    """Center/scale from reference+train only and apply unchanged to validation."""
    width = len(fit_x[0])
    centers = [mean([row[index] for row in fit_x]) for index in range(width)]
    scales = []
    for index, center in enumerate(centers):
        variance = mean([(row[index] - center) ** 2 for row in fit_x])
        scale = sqrt(max(variance, 0.0))
        scales.append(scale if scale > tolerance else 1.0)
    fit_standardized = [
        [(row[index] - centers[index]) / scales[index] for index in range(width)]
        for row in fit_x
    ]
    validation_standardized = [
        [(row[index] - centers[index]) / scales[index] for index in range(width)]
        for row in validation_x
    ]
    return fit_standardized, validation_standardized, centers, scales


def _to_raw_coefficients(
    intercept: float,
    coefficients: Sequence[float],
    centers: Sequence[float],
    scales: Sequence[float],
) -> tuple[float, list[float]]:
    raw = [coefficient / scale for coefficient, scale in zip(coefficients, scales)]
    raw_intercept = intercept - fsum(
        coefficient * center / scale
        for coefficient, center, scale in zip(coefficients, centers, scales)
    )
    return raw_intercept, raw


def _omp_path(
    train_x: Sequence[Sequence[float]],
    train_y: Sequence[float],
    validation_x: Sequence[Sequence[float]],
    validation_y: Sequence[float],
    alpha: float,
    config: CompileConfig,
) -> list[dict[str, Any]]:
    width = len(train_x[0])
    support: list[int] = []
    remaining = set(range(width))
    current_prediction = [mean(train_y)] * len(train_y)
    path: list[dict[str, Any]] = []
    column_means = [mean([row[index] for row in train_x]) for index in range(width)]
    while remaining and len(support) < config.max_sparse_support:
        residual = [actual - predicted for actual, predicted in zip(train_y, current_prediction)]
        selected = max(
            remaining,
            key=lambda index: (
                abs(fsum((row[index] - column_means[index]) * value for row, value in zip(train_x, residual))),
                -index,
            ),
        )
        support.append(selected)
        remaining.remove(selected)
        intercept, coefficients = fit_ridge(
            train_x,
            train_y,
            alpha,
            support=support,
            numerical_tolerance=config.numerical_tolerance,
        )
        current_prediction = predict(train_x, intercept, coefficients, support=support)
        validation_prediction = predict(validation_x, intercept, coefficients, support=support)
        path.append(
            {
                "support": list(support),
                "intercept": intercept,
                "coefficients": coefficients,
                "validation_nmse": nmse(validation_y, validation_prediction),
            }
        )
    return path


def _validate_inputs(
    pgs: PGSDefinition,
    array: ArrayManifest,
    matrices: Sequence[GenotypeMatrix],
    config: CompileConfig,
) -> None:
    validate_builds(pgs, array, matrices)
    array_matrices = matrices[0::2]
    pgs_matrices = matrices[1::2]
    for index, matrix in enumerate(array_matrices):
        validate_matrix_surface(matrix, array.variants, f"array matrix {index}", config.reject_ambiguous_alleles)
    pgs_surface = [as_variant(variant) for variant in pgs.variants]
    for index, matrix in enumerate(pgs_matrices):
        validate_matrix_surface(matrix, pgs_surface, f"PGS matrix {index}", config.reject_ambiguous_alleles)
    for index, (array_matrix, pgs_matrix) in enumerate(zip(array_matrices, pgs_matrices)):
        validate_same_samples(array_matrix, pgs_matrix, f"dataset {index}")


def _weights_to_rows(coefficients: dict[str, float], array: ArrayManifest, tolerance: float) -> list[dict[str, Any]]:
    descriptors = {variant.variant_id: variant for variant in array.variants}
    return [
        {
            "variant_id": variant_id,
            "effect_allele": descriptors[variant_id].allele1,
            "other_allele": descriptors[variant_id].allele0,
            "effect_weight": weight,
            "block_id": descriptors[variant_id].block_id,
        }
        for variant_id, weight in sorted(coefficients.items())
        if abs(weight) > tolerance
    ]


def compile_score(
    pgs: PGSDefinition,
    array: ArrayManifest,
    reference_array: GenotypeMatrix,
    reference_pgs: GenotypeMatrix,
    train_array: GenotypeMatrix,
    train_pgs: GenotypeMatrix,
    validation_array: GenotypeMatrix,
    validation_pgs: GenotypeMatrix,
    config: CompileConfig | None = None,
    provenance: dict[str, str] | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compile a PGS using reference/train only and select parameters on validation."""
    config = config or CompileConfig()
    matrices = [reference_array, reference_pgs, train_array, train_pgs, validation_array, validation_pgs]
    _validate_inputs(pgs, array, matrices, config)

    direct_intercept, direct_coefficients, direct_ids = _direct_coefficients(pgs, array)
    sparse_coefficients = dict(direct_coefficients)
    dense_coefficients = dict(direct_coefficients)
    sparse_intercept = direct_intercept
    dense_intercept = direct_intercept
    blocks: list[dict[str, Any]] = []
    learned_support_ids: set[str] = set()
    dense_learned_support_ids: set[str] = set()
    sparse_threshold_pass = True
    block_ids = sorted({variant.block_id for variant in pgs.variants} | {variant.block_id for variant in array.variants})

    for block_id in block_ids:
        array_ids = [variant.variant_id for variant in array.variants if variant.block_id == block_id]
        missing = [
            variant for variant in pgs.variants
            if variant.block_id == block_id and variant.variant_id not in direct_ids
        ]
        if not missing:
            blocks.append(
                {
                    "block_id": block_id,
                    "status": "no_missing_score",
                    "candidate_count_before_screening": len(array_ids),
                    "candidate_count_after_screening": 0,
                    "candidate_variant_ids": array_ids,
                    "screened_candidates": [],
                    "missing_pgs_variant_ids": [],
                    "dense": {"alpha": None, "intercept": 0.0, "coefficients": [], "validation_nmse": 0.0},
                    "sparse": {"support_variant_ids": [], "intercept": 0.0, "coefficients": [], "validation_nmse": 0.0},
                }
            )
            continue
        if not array_ids:
            raise SchemaError(f"block {block_id}: missing PGS contribution exists but array has no candidates")
        reference_x = _matrix_columns(reference_array, array_ids)
        train_x_only = _matrix_columns(train_array, array_ids)
        fit_x = _concat_rows(reference_x, train_x_only)
        fit_y = _target_for_variants(reference_pgs, missing) + _target_for_variants(train_pgs, missing)
        screen_indices, screening = _screen_candidates(
            fit_x,
            fit_y,
            array_ids,
            config.max_candidates_per_block,
        )
        screened_ids = [array_ids[index] for index in screen_indices]
        fit_x = [[row[index] for index in screen_indices] for row in fit_x]
        validation_x_all = _matrix_columns(validation_array, array_ids)
        validation_x = [[row[index] for index in screen_indices] for row in validation_x_all]
        validation_y = _target_for_variants(validation_pgs, missing)

        fit_x, validation_x, centers, scales = _standardize_from_fit(
            fit_x, validation_x, config.numerical_tolerance
        )
        dense = _fit_dense(fit_x, fit_y, validation_x, validation_y, config)
        path = _omp_path(fit_x, fit_y, validation_x, validation_y, dense["alpha"], config)
        threshold = dense["validation_nmse"] * (1.0 + config.dense_relative_tolerance) + config.numerical_tolerance
        eligible = [item for item in path if item["validation_nmse"] <= threshold]
        selection_status = "threshold_achieved"
        if eligible:
            selected = min(eligible, key=lambda item: (len(item["support"]), item["validation_nmse"]))
        else:
            # Preserve the best development evidence but mark the track blocked.
            # The freeze guard refuses to authorize locked-test access.
            selected = min(path, key=lambda item: (item["validation_nmse"], len(item["support"])))
            selection_status = "blocked_threshold_not_achieved"
            sparse_threshold_pass = False

        dense_raw_intercept, dense_raw_coefficients = _to_raw_coefficients(
            dense["intercept"], dense["coefficients"], centers, scales
        )
        selected_centers = [centers[index] for index in selected["support"]]
        selected_scales = [scales[index] for index in selected["support"]]
        sparse_raw_intercept, sparse_raw_coefficients = _to_raw_coefficients(
            selected["intercept"], selected["coefficients"], selected_centers, selected_scales
        )
        dense_intercept += dense_raw_intercept
        dense_learned_support_ids.update(screened_ids)
        for variant_id, coefficient in zip(screened_ids, dense_raw_coefficients):
            dense_coefficients[variant_id] = dense_coefficients.get(variant_id, 0.0) + coefficient
        sparse_intercept += sparse_raw_intercept
        selected_ids = [screened_ids[index] for index in selected["support"]]
        learned_support_ids.update(selected_ids)
        for variant_id, coefficient in zip(selected_ids, sparse_raw_coefficients):
            sparse_coefficients[variant_id] = sparse_coefficients.get(variant_id, 0.0) + coefficient

        blocks.append(
            {
                "block_id": block_id,
                "status": "compiled",
                "selection_status": selection_status,
                "candidate_count_before_screening": len(array_ids),
                "candidate_count_after_screening": len(screened_ids),
                "candidate_variant_ids": array_ids,
                "screened_candidates": screening,
                "fit_only_standardization": {
                    "centers": centers,
                    "scales": scales,
                    "validation_used": False,
                },
                "missing_pgs_variant_ids": [variant.variant_id for variant in missing],
                "dense": {
                    "alpha": dense["alpha"],
                    "intercept": dense_raw_intercept,
                    "coefficients": dense_raw_coefficients,
                    "validation_nmse": dense["validation_nmse"],
                },
                "sparse": {
                    "support_variant_ids": selected_ids,
                    "intercept": sparse_raw_intercept,
                    "coefficients": sparse_raw_coefficients,
                    "validation_nmse": selected["validation_nmse"],
                    "path": [
                        {"support_size": len(item["support"]), "validation_nmse": item["validation_nmse"]}
                        for item in path
                    ],
                },
            }
        )

    sparse_rows = _weights_to_rows(sparse_coefficients, array, config.numerical_tolerance)
    dense_rows = _weights_to_rows(dense_coefficients, array, config.numerical_tolerance)
    support_fraction = len(learned_support_ids) / len(array.variants)
    dense_total_support = len(dense_rows)
    sparse_total_support = len(sparse_rows)
    model: dict[str, Any] = {
        "schema_version": MODEL_SCHEMA,
        "method": "minimal-support-score-level-ridge",
        "pgs_id": pgs.pgs_id,
        "array_id": array.array_id,
        "build": pgs.build,
        "config": config.to_dict(),
        "input_hashes": provenance or {},
        "sparse": {"intercept": sparse_intercept, "weights": sparse_rows},
        "dense": {"intercept": dense_intercept, "weights": dense_rows},
        "blocks": blocks,
        "dense_learned_support_size": len(dense_learned_support_ids),
        "sparse_learned_support_size": len(learned_support_ids),
        "dense_total_compiled_support_size": dense_total_support,
        "sparse_total_compiled_support_size": sparse_total_support,
        "sparse_to_dense_learned_support_ratio": (
            len(learned_support_ids) / len(dense_learned_support_ids) if dense_learned_support_ids else 0.0
        ),
        "sparse_to_dense_total_support_ratio": (
            sparse_total_support / dense_total_support if dense_total_support else 0.0
        ),
        # Backward-compatible aliases within schema v1 development output.
        "support_size": len(learned_support_ids),
        "compiled_weight_count": sparse_total_support,
        "array_variant_count": len(array.variants),
        "support_fraction": support_fraction,
        "development_status": "unfrozen-validation-complete",
    }
    model["content_sha256"] = sha256_object({key: value for key, value in model.items() if key != "content_sha256"})

    truth = truth_score(pgs, validation_pgs)
    overlap = _score_from_coefficients(validation_array, direct_intercept, direct_coefficients)
    sparse_prediction = score_array_matrix(model, validation_array, "sparse")
    dense_prediction = score_array_matrix(model, validation_array, "dense")
    ancestry = [sample.ancestry for sample in validation_array.samples]
    per_ancestry = {
        "overlap_only": ancestry_metrics(truth, overlap, ancestry),
        "dense_score_transfer": ancestry_metrics(truth, dense_prediction, ancestry),
        "sparse_compiler": ancestry_metrics(truth, sparse_prediction, ancestry),
    }
    report: dict[str, Any] = {
        "schema_version": REPORT_SCHEMA,
        "pgs_id": pgs.pgs_id,
        "array_id": array.array_id,
        "model_content_sha256": model["content_sha256"],
        "metrics": {
            "overlap_only": score_metrics(truth, overlap),
            "dense_score_transfer": score_metrics(truth, dense_prediction),
            "sparse_compiler": score_metrics(truth, sparse_prediction),
        },
        "ancestry_metrics": per_ancestry,
        "worst_ancestry_nmse": {
            method: max((values["nmse"] for values in groups.values()), default=None)
            for method, groups in per_ancestry.items()
        },
        "candidate_count_before_screening": sum(block["candidate_count_before_screening"] for block in blocks),
        "candidate_count_after_screening": sum(block["candidate_count_after_screening"] for block in blocks),
        "dense_learned_support_size": len(dense_learned_support_ids),
        "sparse_learned_support_size": len(learned_support_ids),
        "dense_total_compiled_support_size": dense_total_support,
        "sparse_total_compiled_support_size": sparse_total_support,
        "sparse_to_dense_learned_support_ratio": (
            len(learned_support_ids) / len(dense_learned_support_ids) if dense_learned_support_ids else 0.0
        ),
        "sparse_to_dense_total_support_ratio": (
            sparse_total_support / dense_total_support if dense_total_support else 0.0
        ),
        "support_size": len(learned_support_ids),
        "compiled_weight_count": sparse_total_support,
        "support_fraction": support_fraction,
        "support_fraction_gate_pass": support_fraction <= config.max_support_fraction,
        "sparse_threshold_gate_pass": sparse_threshold_pass,
        "scientific_gate_status": "NOT_EVALUATED_SYNTHETIC_ONLY",
        "external_comparators_required": [
            "frozen_projection_v1.2",
            "per_variant_best_tag",
            "PGS-impute",
            "Minimac4_original_PGS",
        ],
    }
    report["content_sha256"] = sha256_object({key: value for key, value in report.items() if key != "content_sha256"})
    return model, report


def score_array_matrix(model: dict[str, Any], matrix: GenotypeMatrix, branch: str = "sparse") -> list[float]:
    if model.get("schema_version") != MODEL_SCHEMA:
        raise SchemaError("compiled model: unsupported schema_version")
    if branch not in {"sparse", "dense"}:
        raise ValueError("branch must be sparse or dense")
    payload = model[branch]
    coefficients = {row["variant_id"]: float(row["effect_weight"]) for row in payload["weights"]}
    scores = _score_from_coefficients(matrix, float(payload["intercept"]), coefficients)
    if not all(isfinite(value) for value in scores):
        raise ArithmeticError("compiled score produced non-finite values")
    return scores


def attach_external_comparator(
    report: dict[str, Any],
    name: str,
    truth: Sequence[float],
    scores: Sequence[float],
) -> dict[str, Any]:
    """Attach scores produced by an external comparator without importing its code.

    Intended names include ``PGS-impute`` and ``Minimac4_original_PGS``. This is
    an interoperability boundary, not a reimplementation of either method.
    """
    if name not in {"PGS-impute", "Minimac4_original_PGS", "frozen_projection_v1.2", "per_variant_best_tag"}:
        raise ValueError("unknown preregistered comparator")
    updated = {**report, "metrics": {**report.get("metrics", {})}}
    updated["metrics"][name] = score_metrics(truth, scores)
    updated["content_sha256"] = sha256_object({key: value for key, value in updated.items() if key != "content_sha256"})
    return updated
