"""Voxel size selection and sampling grid shared by all implicit lattices."""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

# Upper bound on grid nodes until chunked extraction exists (~1.6 GB of field
# data plus marching-cubes scratch memory).
MAX_GRID_NODES = 400_000_000


def resolve_voxel_size(
    thinnest: float,
    voxels_across: float,
    voxel_size: float | None = None,
    printer_resolution: float | None = None,
    largest: float = math.inf,
) -> float:
    """Pick the grid spacing.

    An explicit ``voxel_size`` always wins. Otherwise the thinnest feature gets
    ``voxels_across`` voxels, capped at ``largest``, but never finer than
    ``printer_resolution``: smaller triangles could not be printed anyway.
    """
    for name, value in (("voxel_size", voxel_size), ("printer_resolution", printer_resolution)):
        if value is not None and not value > 0:
            raise ValueError(f"{name} must be positive")
    if voxel_size is not None:
        h = float(voxel_size)
    else:
        h = max(min(thinnest / voxels_across, largest), printer_resolution or 0.0)
    if h > 0.5 * thinnest:
        warnings.warn(
            f"The thinnest feature ({thinnest:g}) is less than two voxels ({h:g}) across "
            "and may come out broken; use a smaller voxel_size.",
            stacklevel=3,
        )
    return h


@dataclass
class Grid:
    origin: tuple
    shape: tuple
    h: float

    @property
    def upper(self) -> tuple:
        return tuple(o + (n - 1) * self.h for o, n in zip(self.origin, self.shape))


def make_grid(lo, hi, h: float) -> Grid:
    """Grid covering the box ``lo``..``hi`` plus two voxels of empty margin."""
    origin = tuple(float(a) - 2.0 * h for a in lo)
    shape = tuple(int(math.ceil((float(b) - float(a)) / h)) + 5 for a, b in zip(lo, hi))
    n_nodes = shape[0] * shape[1] * shape[2]
    if n_nodes > MAX_GRID_NODES:
        raise MemoryError(
            f"Grid of {shape} ({n_nodes / 1e6:.0f}M nodes) exceeds the current limit of "
            f"{MAX_GRID_NODES / 1e6:.0f}M; increase voxel_size (now {h:g})."
        )
    return Grid(origin, shape, h)
