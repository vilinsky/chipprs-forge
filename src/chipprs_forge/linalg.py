"""Small dependency-free linear algebra routines for deterministic compilation."""

from __future__ import annotations

from math import fsum
from typing import Sequence


class SingularMatrixError(ArithmeticError):
    pass


def column(matrix: Sequence[Sequence[float]], index: int) -> list[float]:
    return [row[index] for row in matrix]


def mean(values: Sequence[float]) -> float:
    if not values:
        raise ValueError("mean requires at least one value")
    return fsum(values) / len(values)


def dot(left: Sequence[float], right: Sequence[float]) -> float:
    if len(left) != len(right):
        raise ValueError("dot product length mismatch")
    return fsum(a * b for a, b in zip(left, right))


def matvec(matrix: Sequence[Sequence[float]], vector: Sequence[float]) -> list[float]:
    return [dot(row, vector) for row in matrix]


def solve_linear(system: Sequence[Sequence[float]], target: Sequence[float], tolerance: float = 1e-12) -> list[float]:
    n = len(target)
    if len(system) != n or any(len(row) != n for row in system):
        raise ValueError("linear system must be square")
    augmented = [list(map(float, row)) + [float(target[index])] for index, row in enumerate(system)]
    for pivot in range(n):
        row_index = max(range(pivot, n), key=lambda index: abs(augmented[index][pivot]))
        if abs(augmented[row_index][pivot]) <= tolerance:
            raise SingularMatrixError("linear system is singular")
        augmented[pivot], augmented[row_index] = augmented[row_index], augmented[pivot]
        pivot_value = augmented[pivot][pivot]
        for column_index in range(pivot, n + 1):
            augmented[pivot][column_index] /= pivot_value
        for row in range(n):
            if row == pivot:
                continue
            factor = augmented[row][pivot]
            if factor == 0:
                continue
            for column_index in range(pivot, n + 1):
                augmented[row][column_index] -= factor * augmented[pivot][column_index]
    return [augmented[index][-1] for index in range(n)]


def fit_ridge(
    matrix: Sequence[Sequence[float]],
    target: Sequence[float],
    alpha: float,
    support: Sequence[int] | None = None,
    numerical_tolerance: float = 1e-12,
) -> tuple[float, list[float]]:
    if not matrix or len(matrix) != len(target):
        raise ValueError("ridge requires non-empty aligned matrix and target")
    width = len(matrix[0])
    if any(len(row) != width for row in matrix):
        raise ValueError("ridge matrix is ragged")
    selected = list(range(width)) if support is None else list(support)
    if not selected:
        return mean(target), []
    x_means = [mean(column(matrix, index)) for index in selected]
    y_mean = mean(target)
    gram = [[0.0 for _ in selected] for _ in selected]
    rhs = [0.0 for _ in selected]
    for row, y_value in zip(matrix, target):
        centered = [row[index] - x_means[offset] for offset, index in enumerate(selected)]
        centered_y = y_value - y_mean
        for j, value_j in enumerate(centered):
            rhs[j] += value_j * centered_y
            for k, value_k in enumerate(centered):
                gram[j][k] += value_j * value_k
    for index in range(len(selected)):
        gram[index][index] += alpha
    coefficients = solve_linear(gram, rhs, numerical_tolerance)
    intercept = y_mean - dot(x_means, coefficients)
    return intercept, coefficients


def predict(
    matrix: Sequence[Sequence[float]],
    intercept: float,
    coefficients: Sequence[float],
    support: Sequence[int] | None = None,
) -> list[float]:
    selected = list(range(len(coefficients))) if support is None else list(support)
    if len(selected) != len(coefficients):
        raise ValueError("support and coefficient length mismatch")
    return [intercept + fsum(row[index] * coefficient for index, coefficient in zip(selected, coefficients)) for row in matrix]

