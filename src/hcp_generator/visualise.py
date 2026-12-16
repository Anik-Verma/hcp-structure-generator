"""3D visualisation of an HCP structure with matplotlib."""
from __future__ import annotations

from itertools import product

import matplotlib.pyplot as plt
import numpy as np

from .neighbours import minimum_image, neighbour_shell


def _layer_index(z: np.ndarray) -> np.ndarray:
    """0, 1, 2, ... for each distinct z-plane (even = A, odd = B)."""
    levels = np.unique(np.round(z, 6))
    return np.searchsorted(levels, np.round(z, 6))


def _draw_box(ax, box: np.ndarray) -> None:
    corners = np.array(list(product([0, 1], repeat=3))) * box
    for i, p in enumerate(corners):
        for j, q in enumerate(corners):
            if i < j and np.sum(p != q) == 1:
                ax.plot(*zip(p, q), color="0.6", lw=0.8)


def plot_structure(
    positions: np.ndarray,
    box: np.ndarray,
    centre_index: int | None = None,
    tol: float = 0.05,
    show_cell: bool = True,
    title: str | None = None,
    save: str | None = None,
    show: bool = True,
):
    """Scatter atoms coloured by A/B layer; highlight one atom and its neighbours.

    centre_index defaults to the atom closest to the middle of the box.
    Returns the matplotlib Figure.
    """
    if centre_index is None:
        centre_index = int(np.argmin(np.linalg.norm(positions - box / 2, axis=1)))

    layers = _layer_index(positions[:, 2])
    is_a = layers % 2 == 0

    fig = plt.figure(figsize=(8, 7))
    ax = fig.add_subplot(projection="3d")
    ax.scatter(*positions[is_a].T, s=70, c="#4c72b0", alpha=0.35, label="A layers")
    ax.scatter(*positions[~is_a].T, s=70, c="#dd8452", alpha=0.35, label="B layers")

    idx, dist = neighbour_shell(positions, box, centre_index, tol)
    centre = positions[centre_index]
    nbrs = centre + minimum_image(positions[idx] - centre, box)  # periodic images
    # colour neighbours by shell: ideal HCP has one shell, real metals split (e.g. 6 + 6)
    shells = np.round(dist, 4)
    palette = ["crimson", "#2ca02c", "#9467bd"]
    for k, level in enumerate(np.unique(shells)):
        sel = shells == level
        colour = palette[k % len(palette)]
        for q in nbrs[sel]:
            ax.plot(*zip(centre, q), color=colour, lw=1.8)
        ax.scatter(*nbrs[sel].T, s=110, c=colour, edgecolors="k",
                   label=f"{int(sel.sum())} neighbours at d = {level:.3f}")
    ax.scatter(*centre, s=180, c="gold", edgecolors="k", label="centre atom")

    if show_cell:
        _draw_box(ax, box)
    ax.set_box_aspect(tuple(box))
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_zlabel("z")
    ax.set_title(title or f"HCP structure: N = {len(positions)}, CN(centre) = {len(idx)}")
    ax.legend(loc="upper left", fontsize=8)
    fig.tight_layout()

    if save:
        fig.savefig(save, dpi=200)
    if show:
        plt.show()
    return fig
