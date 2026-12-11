"""GPU-evaluated TPMS sheet lattices (implicit backend).

The public functions mirror ``lq.topologies.gyroid`` (same argument names and
meaning) but return a :class:`~lq.implicit.mesh.Mesh` instead of a CadQuery
B-rep. ``unit_cell_size`` is the full period of the surface and ``thickness``
is the total sheet thickness (half on each side of the mid-surface).
"""

from __future__ import annotations

import math

import warp as wp

from ._device import resolve_device
from .mesh import Mesh, extract_mesh

# Upper bound on grid nodes until chunked extraction exists (~1.6 GB of field
# data plus marching-cubes scratch memory).
MAX_GRID_NODES = 400_000_000

_AXES = {"x": 0, "y": 1, "z": 2}


@wp.func
def _gyroid(p: wp.vec3, k: float):
    x = k * p[0]
    y = k * p[1]
    z = k * p[2]
    return wp.sin(x) * wp.cos(y) + wp.sin(y) * wp.cos(z) + wp.sin(z) * wp.cos(x)


@wp.func
def _gyroid_grad(p: wp.vec3, k: float):
    x = k * p[0]
    y = k * p[1]
    z = k * p[2]
    return k * wp.vec3(
        wp.cos(x) * wp.cos(y) - wp.sin(z) * wp.sin(x),
        wp.cos(y) * wp.cos(z) - wp.sin(x) * wp.sin(y),
        wp.cos(z) * wp.cos(x) - wp.sin(y) * wp.sin(z),
    )


@wp.func
def _box_sdf(p: wp.vec3, lo: wp.vec3, hi: wp.vec3):
    d = wp.max(lo - p, p - hi)
    return wp.max(d[0], wp.max(d[1], d[2]))


@wp.kernel
def _gyroid_sheet_kernel(
    field: wp.array3d(dtype=wp.float32),
    origin: wp.vec3,
    h: float,
    k: float,
    box_lo: wp.vec3,
    box_hi: wp.vec3,
    t0: float,
    t1: float,
    axis: int,
    s0: float,
    s_len: float,
):
    i, j, l = wp.tid()
    p = origin + wp.vec3(float(i) * h, float(j) * h, float(l) * h)

    # Thickness graded along `axis`, interpolated between cell centres.
    s = wp.clamp((p[axis] - s0) / s_len, 0.0, 1.0)
    t = t0 + (t1 - t0) * s

    # First-order distance to the mid-surface: |g| / |grad g|.
    g = _gyroid(p, k)
    gn = wp.max(wp.length(_gyroid_grad(p, k)), 1.0e-3 * k)
    sheet = wp.abs(g) / gn - 0.5 * t

    # Clip to the lattice bounding box so the mesh is closed.
    field[i, j, l] = wp.max(sheet, _box_sdf(p, box_lo, box_hi))


def gyroid_heterogeneous_lattice(
    unit_cell_size: float,
    min_thickness: float,
    max_thickness: float,
    Nx: int,
    Ny: int,
    Nz: int,
    direction: str = "z",
    *,
    voxel_size: float | None = None,
    device: str | None = None,
) -> Mesh:
    """Gyroid sheet lattice with thickness varying linearly along ``direction``.

    Matches ``lq.topologies.gyroid.gyroid_heterogeneous_lattice``: the first
    and last cells along ``direction`` get ``min_thickness`` and
    ``max_thickness`` at their centres. Unlike the B-rep version the
    thickness varies continuously instead of stepping per cell.

    Args:
        unit_cell_size: Period of the gyroid (edge length of one cell).
        min_thickness: Sheet thickness at the first cell centre.
        max_thickness: Sheet thickness at the last cell centre.
        Nx, Ny, Nz: Number of unit cells along each axis.
        direction: Grading direction, one of ``"x"``, ``"y"``, ``"z"``.
        voxel_size: Grid spacing. Defaults to
            ``min(unit_cell_size / 48, min_thickness / 4)``.
        device: Warp device (``"cuda:0"``, ``"cpu"``...). Defaults to the
            first CUDA device, or the CPU if there is none.

    Returns:
        A closed, outward-oriented triangle mesh.
    """
    if direction not in _AXES:
        raise ValueError(f"Direction {direction} does not exist. The acceptable directions are {list(_AXES)}")
    if min(Nx, Ny, Nz) < 1:
        raise ValueError("Nx, Ny and Nz must be at least 1")
    if unit_cell_size <= 0 or min(min_thickness, max_thickness) <= 0:
        raise ValueError("unit_cell_size and thicknesses must be positive")

    L = float(unit_cell_size)
    h = float(voxel_size) if voxel_size else min(L / 48.0, min(min_thickness, max_thickness) / 4.0)
    if h <= 0:
        raise ValueError("voxel_size must be positive")

    box_hi = (Nx * L, Ny * L, Nz * L)
    pad = 2.0 * h
    origin = (-pad, -pad, -pad)
    shape = tuple(int(math.ceil((b + 2.0 * pad) / h)) + 1 for b in box_hi)
    n_nodes = shape[0] * shape[1] * shape[2]
    if n_nodes > MAX_GRID_NODES:
        raise MemoryError(
            f"Grid of {shape} ({n_nodes / 1e6:.0f}M nodes) exceeds the current limit of "
            f"{MAX_GRID_NODES / 1e6:.0f}M; increase voxel_size (now {h:g})."
        )
    upper = tuple(o + (n - 1) * h for o, n in zip(origin, shape))

    axis = _AXES[direction]
    n_axis = (Nx, Ny, Nz)[axis]
    t1 = max_thickness if n_axis > 1 else min_thickness  # np.linspace(a, b, 1) == [a]
    s0 = 0.5 * L
    s_len = (n_axis - 1) * L if n_axis > 1 else 1.0

    dev = resolve_device(device)
    field = wp.empty(shape, dtype=wp.float32, device=dev)
    wp.launch(
        _gyroid_sheet_kernel,
        dim=shape,
        inputs=[
            field, wp.vec3(*origin), h, 2.0 * math.pi / L,
            wp.vec3(0.0, 0.0, 0.0), wp.vec3(*box_hi),
            float(min_thickness), float(t1), axis, s0, s_len,
        ],
        device=dev,
    )
    return extract_mesh(field, origin, upper)


def gyroid_homogeneous_lattice(
    unit_cell_size: float,
    thickness: float,
    Nx: int,
    Ny: int,
    Nz: int,
    *,
    voxel_size: float | None = None,
    device: str | None = None,
) -> Mesh:
    """Gyroid sheet lattice of constant ``thickness``. See
    :func:`gyroid_heterogeneous_lattice` for the arguments."""
    return gyroid_heterogeneous_lattice(
        unit_cell_size, thickness, thickness, Nx, Ny, Nz,
        voxel_size=voxel_size, device=device,
    )
