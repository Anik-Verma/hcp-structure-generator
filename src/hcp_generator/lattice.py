"""HCP lattice generation (crystallographic: a, c/a, two-atom basis)."""
from __future__ import annotations

import numpy as np

IDEAL_C_OVER_A = float(np.sqrt(8.0 / 3.0))  # ~1.633

# Approximate room-temperature lattice parameters in angstrom: (a, c)
ELEMENTS: dict[str, tuple[float, float]] = {
    "Mg": (3.209, 5.211),
    "Ti": (2.951, 4.686),
    "Zn": (2.665, 4.947),
    "Co": (2.507, 4.069),
    "Zr": (3.232, 5.147),
}

# Orthohexagonal cell (a, a*sqrt(3), c) holds 4 atoms. Fractional coordinates.
# It is orthogonal, so periodic neighbour search works directly.
_ORTHO_BASIS = np.array(
    [
        [0.0, 0.0, 0.0],
        [0.5, 0.5, 0.0],
        [0.0, 1 / 3, 0.5],
        [0.5, 5 / 6, 0.5],
    ]
)


def generate_hcp(
    a: float = 1.0,
    c_over_a: float = IDEAL_C_OVER_A,
    reps: tuple[int, int, int] = (4, 3, 3),
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(positions, box)`` for an orthohexagonal HCP supercell.

    positions : (N, 3) Cartesian coordinates, N = 4 * nx * ny * nz
    box       : (3,) supercell edge lengths (periodic)
    """
    if a <= 0 or c_over_a <= 0:
        raise ValueError("a and c_over_a must be positive")
    if any(int(r) < 1 for r in reps):
        raise ValueError("reps must be >= 1 in every direction")
    c = a * c_over_a
    cell = np.array([a, a * np.sqrt(3.0), c])
    shifts = np.array(
        [[i, j, k] for i in range(reps[0]) for j in range(reps[1]) for k in range(reps[2])]
    )
    frac = (shifts[:, None, :] + _ORTHO_BASIS[None, :, :]).reshape(-1, 3)
    return frac * cell, cell * np.array(reps)
