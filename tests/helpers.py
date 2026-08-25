from __future__ import annotations

import json
from pathlib import Path

from chipprs_forge.canonical import load_json, write_canonical_json
from chipprs_forge.compiler import compile_score
from chipprs_forge.io import load_array, load_config, load_matrix, load_pgs
from chipprs_forge.synthetic import generate_synthetic_bundle


ROOT = Path(__file__).resolve().parents[1]


def build_bundle(directory: Path):
    paths = generate_synthetic_bundle(load_json(ROOT / "configs" / "synthetic.json"), directory)
    model, report = compile_score(
        load_pgs(paths["pgs"]),
        load_array(paths["array"]),
        load_matrix(paths["reference_array"]),
        load_matrix(paths["reference_pgs"]),
        load_matrix(paths["train_array"]),
        load_matrix(paths["train_pgs"]),
        load_matrix(paths["validation_array"]),
        load_matrix(paths["validation_pgs"]),
        load_config(ROOT / "configs" / "compiler.json"),
    )
    model_path = directory / "model.json"
    report_path = directory / "report.json"
    write_canonical_json(model_path, model)
    write_canonical_json(report_path, report)
    return paths, model, report, model_path, report_path


def mutate_json(path: Path, mutator) -> Path:
    value = json.loads(path.read_text(encoding="utf-8"))
    mutator(value)
    write_canonical_json(path, value)
    return path

