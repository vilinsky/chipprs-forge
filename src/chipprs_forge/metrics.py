"""Predeclared score-level accuracy and stratification metrics."""

from __future__ import annotations

from math import fsum, sqrt
from typing import Iterable, Sequence


def _aligned(truth: Sequence[float], estimate: Sequence[float]) -> None:
    if not truth or len(truth) != len(estimate):
        raise ValueError("truth and estimate must be non-empty and aligned")


def average(values: Sequence[float]) -> float:
    if not values:
        raise ValueError("average requires values")
    return fsum(values) / len(values)


def variance(values: Sequence[float]) -> float:
    center = average(values)
    return fsum((value - center) ** 2 for value in values) / len(values)


def mse(truth: Sequence[float], estimate: Sequence[float]) -> float:
    _aligned(truth, estimate)
    return fsum((actual - predicted) ** 2 for actual, predicted in zip(truth, estimate)) / len(truth)


def nmse(truth: Sequence[float], estimate: Sequence[float], tolerance: float = 1e-15) -> float:
    error = mse(truth, estimate)
    scale = variance(truth)
    if scale <= tolerance:
        return 0.0 if error <= tolerance else float("inf")
    return error / scale


def pearson(truth: Sequence[float], estimate: Sequence[float]) -> float:
    _aligned(truth, estimate)
    truth_mean = average(truth)
    estimate_mean = average(estimate)
    covariance = fsum((x - truth_mean) * (y - estimate_mean) for x, y in zip(truth, estimate))
    truth_scale = sqrt(fsum((x - truth_mean) ** 2 for x in truth))
    estimate_scale = sqrt(fsum((y - estimate_mean) ** 2 for y in estimate))
    if truth_scale == 0 or estimate_scale == 0:
        return 0.0
    return covariance / (truth_scale * estimate_scale)


def ranks(values: Sequence[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda item: item[1])
    output = [0.0] * len(values)
    cursor = 0
    while cursor < len(indexed):
        end = cursor + 1
        while end < len(indexed) and indexed[end][1] == indexed[cursor][1]:
            end += 1
        average_rank = (cursor + 1 + end) / 2.0
        for index in range(cursor, end):
            output[indexed[index][0]] = average_rank
        cursor = end
    return output


def spearman(truth: Sequence[float], estimate: Sequence[float]) -> float:
    _aligned(truth, estimate)
    return pearson(ranks(truth), ranks(estimate))


def calibration(truth: Sequence[float], estimate: Sequence[float]) -> tuple[float, float]:
    """Return intercept and slope from truth ~ intercept + slope * estimate."""
    _aligned(truth, estimate)
    estimate_mean = average(estimate)
    truth_mean = average(truth)
    denominator = fsum((value - estimate_mean) ** 2 for value in estimate)
    if denominator == 0:
        return truth_mean, 0.0
    slope = fsum((x - estimate_mean) * (y - truth_mean) for x, y in zip(estimate, truth)) / denominator
    return truth_mean - slope * estimate_mean, slope


def percentile_positions(values: Sequence[float]) -> list[float]:
    if len(values) == 1:
        return [0.5]
    ranked = ranks(values)
    return [(rank - 1.0) / (len(values) - 1.0) for rank in ranked]


def percentile_mae(truth: Sequence[float], estimate: Sequence[float]) -> float:
    _aligned(truth, estimate)
    truth_percentiles = percentile_positions(truth)
    estimate_percentiles = percentile_positions(estimate)
    return average([abs(left - right) for left, right in zip(truth_percentiles, estimate_percentiles)])


def top_fraction_reclassification(truth: Sequence[float], estimate: Sequence[float], fraction: float) -> float:
    _aligned(truth, estimate)
    if fraction <= 0 or fraction >= 1:
        raise ValueError("fraction must lie in (0,1)")
    count = max(1, int(round(len(truth) * fraction)))
    truth_top = {index for index, _ in sorted(enumerate(truth), key=lambda item: (-item[1], item[0]))[:count]}
    estimate_top = {index for index, _ in sorted(enumerate(estimate), key=lambda item: (-item[1], item[0]))[:count]}
    return len(truth_top.symmetric_difference(estimate_top)) / len(truth)


def quantile(values: Iterable[float], probability: float) -> float:
    ordered = sorted(values)
    if not ordered:
        raise ValueError("quantile requires values")
    if probability < 0 or probability > 1:
        raise ValueError("probability must lie in [0,1]")
    position = probability * (len(ordered) - 1)
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    fraction = position - lower
    return ordered[lower] * (1.0 - fraction) + ordered[upper] * fraction


def score_metrics(truth: Sequence[float], estimate: Sequence[float]) -> dict[str, float]:
    _aligned(truth, estimate)
    intercept, slope = calibration(truth, estimate)
    absolute_errors = [abs(actual - predicted) for actual, predicted in zip(truth, estimate)]
    return {
        "nmse": nmse(truth, estimate),
        "mse": mse(truth, estimate),
        "pearson": pearson(truth, estimate),
        "spearman": spearman(truth, estimate),
        "calibration_intercept": intercept,
        "calibration_slope": slope,
        "percentile_mae": percentile_mae(truth, estimate),
        "top_5pct_reclassification": top_fraction_reclassification(truth, estimate, 0.05),
        "top_10pct_reclassification": top_fraction_reclassification(truth, estimate, 0.10),
        "p95_absolute_error": quantile(absolute_errors, 0.95),
    }


def ancestry_metrics(
    truth: Sequence[float],
    estimate: Sequence[float],
    ancestries: Sequence[str],
) -> dict[str, dict[str, float]]:
    _aligned(truth, estimate)
    if len(ancestries) != len(truth):
        raise ValueError("ancestry labels must align with scores")
    output: dict[str, dict[str, float]] = {}
    for ancestry in sorted(set(ancestries)):
        indices = [index for index, value in enumerate(ancestries) if value == ancestry]
        if len(indices) < 2:
            continue
        output[ancestry] = score_metrics(
            [truth[index] for index in indices],
            [estimate[index] for index in indices],
        )
    return output

