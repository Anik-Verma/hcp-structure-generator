"""Interatomic distances, nearest neighbours and coordination number (periodic)."""
from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree


def minimum_image(diff: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Wrap displacement vectors to the nearest periodic image."""
    return diff - box * np.round(diff / box)


def _check_box(box: np.ndarray, cutoff: float) -> None:
    if np.min(box) <= 2.0 * cutoff:
        raise ValueError(
            "Supercell too small for periodic neighbour search: every edge must "
            f"exceed 2 x cutoff ({2 * cutoff:.3f}). Increase reps."
        )


def nearest_neighbour_distance(positions: np.ndarray, box: np.ndarray) -> float:
    """Smallest interatomic distance in the periodic structure."""
    d, _ = cKDTree(positions, boxsize=box).query(positions, k=2)
    return float(d[:, 1].min())


def neighbour_shell(
    positions: np.ndarray, box: np.ndarray, index: int, tol: float = 0.05
) -> tuple[np.ndarray, np.ndarray]:
    """Indices and distances of one atom's first shell (within d_nn * (1 + tol))."""
    d_nn = nearest_neighbour_distance(positions, box)
    cutoff = d_nn * (1.0 + tol)
    _check_box(box, cutoff)
    tree = cKDTree(positions, boxsize=box)
    idx = [i for i in tree.query_ball_point(positions[index], cutoff) if i != index]
    diff = minimum_image(positions[idx] - positions[index], box)
    return np.array(idx, dtype=int), np.linalg.norm(diff, axis=1)


def coordination_numbers(
    positions: np.ndarray, box: np.ndarray, tol: float = 0.05
) -> tuple[np.ndarray, float]:
    """Coordination number of every atom, plus the nearest-neighbour distance."""
    d_nn = nearest_neighbour_distance(positions, box)
    cutoff = d_nn * (1.0 + tol)
    _check_box(box, cutoff)
    tree = cKDTree(positions, boxsize=box)
    counts = tree.query_ball_point(positions, cutoff, return_length=True) - 1
    return np.asarray(counts), d_nn


def shell_summary(
    positions: np.ndarray, box: np.ndarray, index: int = 0, tol: float = 0.05
) -> dict[float, int]:
    """Group one atom's first-shell distances: ``{distance: count}``.

    For ideal c/a this is a single entry (12 at a). For real metals it
    splits, e.g. 6 in-plane + 6 out-of-plane neighbours.
    """
    _, dist = neighbour_shell(positions, box, index, tol)
    values, counts = np.unique(np.round(dist, 4), return_counts=True)
    return {float(v): int(c) for v, c in zip(values, counts)}
