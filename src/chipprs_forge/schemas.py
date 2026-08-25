"""Strict input schemas and cross-file consistency validation."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
from typing import Any, Iterable


DNA_ALLELES = frozenset({"A", "C", "G", "T"})
AMBIGUOUS_PAIRS = frozenset({frozenset({"A", "T"}), frozenset({"C", "G"})})


class SchemaError(ValueError):
    """Raised when an input violates a declared schema or cross-file contract."""


def _required(mapping: dict[str, Any], key: str, context: str) -> Any:
    if key not in mapping:
        raise SchemaError(f"{context}: missing required field {key!r}")
    return mapping[key]


def normalize_allele(value: Any, context: str) -> str:
    allele = str(value).strip().upper()
    if allele not in DNA_ALLELES:
        raise SchemaError(f"{context}: allele must be one of A/C/G/T, got {value!r}")
    return allele


@dataclass(frozen=True)
class Variant:
    variant_id: str
    chromosome: str
    position: int
    allele0: str
    allele1: str
    block_id: str

    @classmethod
    def from_dict(cls, value: dict[str, Any], context: str) -> "Variant":
        variant_id = str(_required(value, "variant_id", context)).strip()
        chromosome = str(_required(value, "chromosome", context)).strip().removeprefix("chr")
        block_id = str(_required(value, "block_id", context)).strip()
        try:
            position = int(_required(value, "position", context))
        except (TypeError, ValueError) as error:
            raise SchemaError(f"{context}: position must be an integer") from error
        if not variant_id or not chromosome or not block_id or position <= 0:
            raise SchemaError(f"{context}: variant_id, chromosome, block_id and positive position are required")
        allele0 = normalize_allele(_required(value, "allele0", context), context)
        allele1 = normalize_allele(_required(value, "allele1", context), context)
        if allele0 == allele1:
            raise SchemaError(f"{context}: allele0 and allele1 must differ")
        return cls(variant_id, chromosome, position, allele0, allele1, block_id)

    def allele_pair(self) -> frozenset[str]:
        return frozenset({self.allele0, self.allele1})

    def to_dict(self) -> dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "chromosome": self.chromosome,
            "position": self.position,
            "allele0": self.allele0,
            "allele1": self.allele1,
            "block_id": self.block_id,
        }


@dataclass(frozen=True)
class PGSVariant:
    variant_id: str
    chromosome: str
    position: int
    effect_allele: str
    other_allele: str
    effect_weight: float
    block_id: str

    @classmethod
    def from_dict(cls, value: dict[str, Any], context: str) -> "PGSVariant":
        surrogate = {
            **value,
            "allele0": _required(value, "other_allele", context),
            "allele1": _required(value, "effect_allele", context),
        }
        base = Variant.from_dict(surrogate, context)
        try:
            weight = float(_required(value, "effect_weight", context))
        except (TypeError, ValueError) as error:
            raise SchemaError(f"{context}: effect_weight must be numeric") from error
        if not isfinite(weight):
            raise SchemaError(f"{context}: effect_weight must be finite")
        return cls(
            base.variant_id,
            base.chromosome,
            base.position,
            base.allele1,
            base.allele0,
            weight,
            base.block_id,
        )

    def allele_pair(self) -> frozenset[str]:
        return frozenset({self.effect_allele, self.other_allele})

    def to_dict(self) -> dict[str, Any]:
        return {
            "variant_id": self.variant_id,
            "chromosome": self.chromosome,
            "position": self.position,
            "effect_allele": self.effect_allele,
            "other_allele": self.other_allele,
            "effect_weight": self.effect_weight,
            "block_id": self.block_id,
        }


@dataclass(frozen=True)
class PGSDefinition:
    pgs_id: str
    build: str
    variants: tuple[PGSVariant, ...]
    intercept: float = 0.0

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "PGSDefinition":
        if value.get("schema_version") != "chipprs-forge.pgs.v1":
            raise SchemaError("PGS: unsupported schema_version")
        variants = tuple(
            PGSVariant.from_dict(item, f"PGS variants[{index}]")
            for index, item in enumerate(_required(value, "variants", "PGS"))
        )
        _validate_unique_ids((item.variant_id for item in variants), "PGS variants")
        if not variants:
            raise SchemaError("PGS: at least one variant is required")
        try:
            intercept = float(value.get("intercept", 0.0))
        except (TypeError, ValueError) as error:
            raise SchemaError("PGS: intercept must be numeric") from error
        if not isfinite(intercept):
            raise SchemaError("PGS: intercept must be finite")
        return cls(
            str(_required(value, "pgs_id", "PGS")),
            str(_required(value, "build", "PGS")),
            variants,
            intercept,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": "chipprs-forge.pgs.v1",
            "pgs_id": self.pgs_id,
            "build": self.build,
            "intercept": self.intercept,
            "variants": [variant.to_dict() for variant in self.variants],
        }


@dataclass(frozen=True)
class ArrayManifest:
    array_id: str
    build: str
    variants: tuple[Variant, ...]

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "ArrayManifest":
        if value.get("schema_version") != "chipprs-forge.array.v1":
            raise SchemaError("array manifest: unsupported schema_version")
        variants = tuple(
            Variant.from_dict(item, f"array variants[{index}]")
            for index, item in enumerate(_required(value, "variants", "array manifest"))
        )
        _validate_unique_ids((item.variant_id for item in variants), "array variants")
        if not variants:
            raise SchemaError("array manifest: at least one variant is required")
        return cls(str(_required(value, "array_id", "array manifest")), str(_required(value, "build", "array manifest")), variants)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": "chipprs-forge.array.v1",
            "array_id": self.array_id,
            "build": self.build,
            "variants": [variant.to_dict() for variant in self.variants],
        }


@dataclass(frozen=True)
class Sample:
    sample_id: str
    family_id: str
    ancestry: str

    @classmethod
    def from_dict(cls, value: dict[str, Any], context: str) -> "Sample":
        fields = [str(_required(value, key, context)).strip() for key in ("sample_id", "family_id", "ancestry")]
        if not all(fields):
            raise SchemaError(f"{context}: sample_id, family_id and ancestry must be non-empty")
        return cls(*fields)

    def to_dict(self) -> dict[str, str]:
        return {"sample_id": self.sample_id, "family_id": self.family_id, "ancestry": self.ancestry}


@dataclass(frozen=True)
class GenotypeMatrix:
    build: str
    samples: tuple[Sample, ...]
    variants: tuple[Variant, ...]
    dosages: tuple[tuple[float, ...], ...]

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "GenotypeMatrix":
        if value.get("schema_version") != "chipprs-forge.genotype-matrix.v1":
            raise SchemaError("genotype matrix: unsupported schema_version")
        samples = tuple(
            Sample.from_dict(item, f"samples[{index}]")
            for index, item in enumerate(_required(value, "samples", "genotype matrix"))
        )
        variants = tuple(
            Variant.from_dict(item, f"variants[{index}]")
            for index, item in enumerate(_required(value, "variants", "genotype matrix"))
        )
        _validate_unique_ids((item.sample_id for item in samples), "samples")
        _validate_unique_ids((item.variant_id for item in variants), "matrix variants")
        raw_rows = _required(value, "dosages", "genotype matrix")
        if len(raw_rows) != len(samples):
            raise SchemaError("genotype matrix: dosage row count does not match samples")
        rows: list[tuple[float, ...]] = []
        for row_index, raw_row in enumerate(raw_rows):
            if len(raw_row) != len(variants):
                raise SchemaError(f"genotype matrix: row {row_index} width does not match variants")
            row: list[float] = []
            for column_index, raw in enumerate(raw_row):
                try:
                    dosage = float(raw)
                except (TypeError, ValueError) as error:
                    raise SchemaError(f"genotype matrix: dosage[{row_index},{column_index}] is not numeric") from error
                if not isfinite(dosage) or dosage < 0.0 or dosage > 2.0:
                    raise SchemaError(f"genotype matrix: dosage[{row_index},{column_index}] must be finite in [0,2]")
                row.append(dosage)
            rows.append(tuple(row))
        if not samples or not variants:
            raise SchemaError("genotype matrix: samples and variants must be non-empty")
        return cls(str(_required(value, "build", "genotype matrix")), samples, variants, tuple(rows))

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": "chipprs-forge.genotype-matrix.v1",
            "build": self.build,
            "samples": [sample.to_dict() for sample in self.samples],
            "variants": [variant.to_dict() for variant in self.variants],
            "dosages": [list(row) for row in self.dosages],
        }


@dataclass(frozen=True)
class CompileConfig:
    ridge_alphas: tuple[float, ...] = (0.001, 0.01, 0.1, 1.0, 10.0)
    dense_relative_tolerance: float = 0.02
    reject_ambiguous_alleles: bool = True
    max_support_fraction: float = 0.25
    max_candidates_per_block: int = 128
    max_sparse_support: int = 32
    numerical_tolerance: float = 1e-12

    @classmethod
    def from_dict(cls, value: dict[str, Any]) -> "CompileConfig":
        raw_alphas = value.get("ridge_alphas", cls.ridge_alphas)
        try:
            alphas = tuple(float(item) for item in raw_alphas)
            tolerance = float(value.get("dense_relative_tolerance", cls.dense_relative_tolerance))
            support = float(value.get("max_support_fraction", cls.max_support_fraction))
            max_candidates = int(value.get("max_candidates_per_block", cls.max_candidates_per_block))
            max_sparse = int(value.get("max_sparse_support", cls.max_sparse_support))
            numerical = float(value.get("numerical_tolerance", cls.numerical_tolerance))
        except (TypeError, ValueError) as error:
            raise SchemaError("compiler config: numeric fields are malformed") from error
        if not alphas or any((not isfinite(item) or item <= 0) for item in alphas):
            raise SchemaError("compiler config: ridge_alphas must be finite and positive")
        if (
            tolerance < 0
            or support <= 0
            or support > 1
            or max_candidates <= 0
            or max_sparse <= 0
            or max_sparse > max_candidates
            or numerical <= 0
        ):
            raise SchemaError("compiler config: invalid tolerance/support values")
        return cls(
            alphas,
            tolerance,
            bool(value.get("reject_ambiguous_alleles", cls.reject_ambiguous_alleles)),
            support,
            max_candidates,
            max_sparse,
            numerical,
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "ridge_alphas": list(self.ridge_alphas),
            "dense_relative_tolerance": self.dense_relative_tolerance,
            "reject_ambiguous_alleles": self.reject_ambiguous_alleles,
            "max_support_fraction": self.max_support_fraction,
            "max_candidates_per_block": self.max_candidates_per_block,
            "max_sparse_support": self.max_sparse_support,
            "numerical_tolerance": self.numerical_tolerance,
        }


def _validate_unique_ids(values: Iterable[str], context: str) -> None:
    seen: set[str] = set()
    duplicates: set[str] = set()
    for value in values:
        if value in seen:
            duplicates.add(value)
        seen.add(value)
    if duplicates:
        raise SchemaError(f"{context}: duplicate identifiers: {sorted(duplicates)}")


def validate_variant_match(left: Variant, right: Variant, context: str, reject_ambiguous: bool = True) -> None:
    if left.chromosome != right.chromosome or left.position != right.position:
        raise SchemaError(f"{context}: chromosome/position mismatch for {left.variant_id}")
    if left.allele_pair() != right.allele_pair():
        raise SchemaError(f"{context}: allele mismatch for {left.variant_id}")
    if left.block_id != right.block_id:
        raise SchemaError(f"{context}: block mismatch for {left.variant_id}")
    if reject_ambiguous and left.allele_pair() in AMBIGUOUS_PAIRS:
        raise SchemaError(f"{context}: strand-ambiguous allele pair rejected for {left.variant_id}")


def as_variant(pgs_variant: PGSVariant) -> Variant:
    return Variant(
        pgs_variant.variant_id,
        pgs_variant.chromosome,
        pgs_variant.position,
        pgs_variant.other_allele,
        pgs_variant.effect_allele,
        pgs_variant.block_id,
    )


def validate_builds(pgs: PGSDefinition, array: ArrayManifest, matrices: Iterable[GenotypeMatrix]) -> None:
    builds = {pgs.build, array.build, *(matrix.build for matrix in matrices)}
    if len(builds) != 1:
        raise SchemaError(f"genome build mismatch: {sorted(builds)}")


def validate_matrix_surface(
    matrix: GenotypeMatrix,
    expected: Iterable[Variant],
    context: str,
    reject_ambiguous: bool,
) -> None:
    expected_by_id = {variant.variant_id: variant for variant in expected}
    actual_by_id = {variant.variant_id: variant for variant in matrix.variants}
    if set(expected_by_id) != set(actual_by_id):
        missing = sorted(set(expected_by_id) - set(actual_by_id))
        extra = sorted(set(actual_by_id) - set(expected_by_id))
        raise SchemaError(f"{context}: variant surface mismatch; missing={missing}, extra={extra}")
    for variant_id, expected_variant in expected_by_id.items():
        validate_variant_match(
            expected_variant,
            actual_by_id[variant_id],
            context,
            reject_ambiguous,
        )


def validate_same_samples(left: GenotypeMatrix, right: GenotypeMatrix, context: str) -> None:
    if left.samples != right.samples:
        raise SchemaError(f"{context}: sample identity/order differs between array and PGS matrices")
