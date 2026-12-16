"""Export structures to common file formats."""
from __future__ import annotations

from pathlib import Path

import numpy as np


def write_xyz(path: str | Path, positions: np.ndarray, box: np.ndarray, symbol: str = "X") -> None:
    """Write an extended-XYZ file (viewable in OVITO, VESTA, ASE)."""
    lx, ly, lz = (float(v) for v in box)
    lines = [
        str(len(positions)),
        f'Lattice="{lx:.6f} 0 0 0 {ly:.6f} 0 0 0 {lz:.6f}" Properties=species:S:1:pos:R:3 pbc="T T T"',
    ]
    lines += [f"{symbol} {x:.6f} {y:.6f} {z:.6f}" for x, y, z in positions]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
