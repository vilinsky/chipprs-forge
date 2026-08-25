"""Deterministic synthetic generator for unit and integration tests only."""

from __future__ import annotations

import random
from pathlib import Path
from typing import Any

from .canonical import write_canonical_json


ALLELE_PAIRS = (("A", "C"), ("A", "G"), ("C", "T"), ("G", "T"))
ROLES = ("reference", "train", "validation", "locked_test")


def _clip(value: float) -> float:
    return min(2.0, max(0.0, value))


def generate_synthetic_bundle(config: dict[str, Any], output_directory: str | Path) -> dict[str, Path]:
    if config.get("schema_version") != "chipprs-forge.synthetic-config.v1":
        raise ValueError("unsupported synthetic config schema")
    rng = random.Random(int(config["seed"]))
    destination = Path(output_directory)
    destination.mkdir(parents=True, exist_ok=True)
    block_count = int(config["block_count"])
    pgs_per_block = int(config["pgs_variants_per_block"])
    array_per_block = int(config["array_variants_per_block"])
    if pgs_per_block != 4 or array_per_block < 8:
        raise ValueError("v1 synthetic generator requires 4 PGS and at least 8 array variants per block")
    build = str(config["build"])
    chromosome = str(config["chromosome"])

    pgs_variants: list[dict[str, Any]] = []
    array_variants: list[dict[str, Any]] = []
    positions = 1_000_000
    for block in range(block_count):
        block_id = f"block-{block + 1:02d}"
        for index in range(pgs_per_block):
            allele0, allele1 = ALLELE_PAIRS[(block * pgs_per_block + index) % len(ALLELE_PAIRS)]
            pgs_variants.append(
                {
                    "variant_id": f"pgs-b{block + 1}-v{index + 1}",
                    "chromosome": chromosome,
                    "position": positions,
                    "other_allele": allele0,
                    "effect_allele": allele1,
                    "effect_weight": round(rng.uniform(-0.7, 0.7), 8),
                    "block_id": block_id,
                }
            )
            if index == 0:
                array_variants.append(
                    {
                        "variant_id": f"pgs-b{block + 1}-v{index + 1}",
                        "chromosome": chromosome,
                        "position": positions,
                        "allele0": allele0,
                        "allele1": allele1,
                        "block_id": block_id,
                    }
                )
            positions += 1
        for index in range(array_per_block - 1):
            allele0, allele1 = ALLELE_PAIRS[(block + index + 1) % len(ALLELE_PAIRS)]
            array_variants.append(
                {
                    "variant_id": f"array-b{block + 1}-p{index + 1}",
                    "chromosome": chromosome,
                    "position": positions,
                    "allele0": allele0,
                    "allele1": allele1,
                    "block_id": block_id,
                }
            )
            positions += 1

    pgs = {
        "schema_version": "chipprs-forge.pgs.v1",
        "pgs_id": "SYNTHETIC_PGS_001",
        "build": build,
        "variants": pgs_variants,
    }
    array = {
        "schema_version": "chipprs-forge.array.v1",
        "array_id": "SYNTHETIC_ARRAY_001",
        "build": build,
        "variants": array_variants,
    }
    pgs_path = destination / "pgs.json"
    array_path = destination / "array.json"
    write_canonical_json(pgs_path, pgs)
    write_canonical_json(array_path, array)

    split_manifest: dict[str, Any] = {
        "schema_version": "chipprs-forge.split-manifest.v1",
        "seed": int(config["seed"]),
        "partitions": {},
    }
    paths: dict[str, Path] = {"pgs": pgs_path, "array": array_path}
    ancestries = list(config["ancestries"])
    sample_counts = config["samples"]
    global_index = 0
    for role in ROLES:
        count = int(sample_counts[role])
        samples: list[dict[str, str]] = []
        array_rows: list[list[float]] = []
        pgs_rows: list[list[float]] = []
        for local_index in range(count):
            global_index += 1
            ancestry = ancestries[local_index % len(ancestries)]
            sample = {
                "sample_id": f"{role[:3]}-{global_index:04d}",
                "family_id": f"family-{global_index:04d}",
                "ancestry": ancestry,
            }
            samples.append(sample)
            pgs_values: dict[str, float] = {}
            array_values: dict[str, float] = {}
            ancestry_shift = {ancestries[index]: (index - (len(ancestries) - 1) / 2) * 0.05 for index in range(len(ancestries))}[ancestry]
            for block in range(block_count):
                z1 = rng.uniform(-1.0, 1.0) + ancestry_shift
                z2 = rng.uniform(-1.0, 1.0) - ancestry_shift
                direct = _clip(1.0 + 0.30 * z1)
                proxy1 = _clip(1.0 + 0.50 * z1)
                proxy2 = _clip(1.0 + 0.50 * z2)
                pgs_values[f"pgs-b{block + 1}-v1"] = direct
                # Small irreducible terms keep the dense validation error away
                # from machine zero. The aggregate remains mostly determined by
                # proxy1/proxy2, so the intended minimal sparse support is clear.
                pgs_values[f"pgs-b{block + 1}-v2"] = _clip(1.0 + 0.40 * z1 + rng.uniform(-0.025, 0.025))
                pgs_values[f"pgs-b{block + 1}-v3"] = _clip(1.0 + 0.40 * z2 + rng.uniform(-0.025, 0.025))
                pgs_values[f"pgs-b{block + 1}-v4"] = _clip(
                    1.0 + 0.25 * z1 - 0.20 * z2 + rng.uniform(-0.025, 0.025)
                )
                array_values[f"pgs-b{block + 1}-v1"] = direct
                array_values[f"array-b{block + 1}-p1"] = proxy1
                array_values[f"array-b{block + 1}-p2"] = proxy2
                for proxy_index in range(3, array_per_block):
                    noise = rng.uniform(-0.45, 0.45)
                    array_values[f"array-b{block + 1}-p{proxy_index}"] = _clip(
                        1.0 + 0.04 * z1 - 0.03 * z2 + noise
                    )
            array_rows.append([array_values[variant["variant_id"]] for variant in array_variants])
            pgs_rows.append([pgs_values[variant["variant_id"]] for variant in pgs_variants])

        split_manifest["partitions"][role] = [
            {"sample_id": sample["sample_id"], "family_id": sample["family_id"]}
            for sample in samples
        ]
        array_matrix = {
            "schema_version": "chipprs-forge.genotype-matrix.v1",
            "build": build,
            "samples": samples,
            "variants": array_variants,
            "dosages": array_rows,
        }
        pgs_matrix_variants = [
            {
                "variant_id": variant["variant_id"],
                "chromosome": variant["chromosome"],
                "position": variant["position"],
                "allele0": variant["other_allele"],
                "allele1": variant["effect_allele"],
                "block_id": variant["block_id"],
            }
            for variant in pgs_variants
        ]
        pgs_matrix = {
            "schema_version": "chipprs-forge.genotype-matrix.v1",
            "build": build,
            "samples": samples,
            "variants": pgs_matrix_variants,
            "dosages": pgs_rows,
        }
        array_matrix_path = destination / f"{role}-array.json"
        pgs_matrix_path = destination / f"{role}-pgs.json"
        write_canonical_json(array_matrix_path, array_matrix)
        write_canonical_json(pgs_matrix_path, pgs_matrix)
        paths[f"{role}_array"] = array_matrix_path
        paths[f"{role}_pgs"] = pgs_matrix_path

    split_path = destination / "split-manifest.json"
    write_canonical_json(split_path, split_manifest)
    paths["split_manifest"] = split_path
    return paths
