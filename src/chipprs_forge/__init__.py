"""Sparse score-level LD compilation for genotyping arrays."""

from .compiler import compile_score, score_array_matrix
from .guard import LockedTestAccessError, create_freeze_token, verify_freeze_token
from .metrics import score_metrics
from .schemas import CompileConfig, SchemaError

__all__ = [
    "CompileConfig",
    "LockedTestAccessError",
    "SchemaError",
    "compile_score",
    "create_freeze_token",
    "score_array_matrix",
    "score_metrics",
    "verify_freeze_token",
]

__version__ = "0.1.0"

