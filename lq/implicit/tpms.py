"""TPMS sheet lattices evaluated as implicit fields.

The public functions mirror ``lq.topologies`` (same argument names and
meaning) but return a :class:`~lq.implicit.mesh.Mesh` instead of a CadQuery
B-rep. ``thickness`` is the total sheet thickness (half on each side of the
mid-surface). Thickness is interpolated between cell centres, so it varies
continuously instead of stepping from cell to cell.

All lattices accept these keyword arguments:

    voxel_size: grid spacing. Default: thinnest wall / 3, at most 1/32 cell.
    printer_resolution: lower limit for the default voxel size.
    device: Warp device, e.g. "cuda:0" or "cpu". Default: GPU if available.
"""

from __future__ import annotations

import math

import numpy as np
import warp as wp

from ._device import run_on_device
from ._grading import sheet_thicknesses
from ._grid import make_grid, resolve_voxel_size
from .mesh import Mesh, extract_mesh

_AXES = {"x": 0, "y": 1, "z": 2}

_GYROID = 0
_SCHWARTZ_P = 1
_SCHWARTZ_D = 2
_GYROID_TO_P = 3


# Each function returns (gradient, value); the gradient is with respect to the
# phase q. Phases match the B-rep patches in lq.topologies.

@wp.func
def _gyroid(q: wp.vec3):
    sx, sy, sz = wp.sin(q[0]), wp.sin(q[1]), wp.sin(q[2])
    cx, cy, cz = wp.cos(q[0]), wp.cos(q[1]), wp.cos(q[2])
    return wp.vec4(
        cx * cy - sz * sx,
        -sx * sy - cy * cz,
        sy * sz + cz * cx,
        sx * cy - sy * cz + sz * cx,
    )


@wp.func
def _schwartz_p(q: wp.vec3):
    return wp.vec4(
        -wp.sin(q[0]), -wp.sin(q[1]), -wp.sin(q[2]),
        wp.cos(q[0]) + wp.cos(q[1]) + wp.cos(q[2]),
    )


@wp.func
def _schwartz_d(q: wp.vec3):
    sx, sy, sz = wp.sin(q[0]), wp.sin(q[1]), wp.sin(q[2])
    cx, cy, cz = wp.cos(q[0]), wp.cos(q[1]), wp.cos(q[2])
    return wp.vec4(
        cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz,
        sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz,
        sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz,
        sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz,
    )


@wp.func
def _gyroid_to_p(q: wp.vec3):
    # Gyroid for q.x < pi, Schwartz P for q.x > 2 pi, smooth blend between.
    g = _gyroid(q)
    p = _schwartz_p(q - wp.vec3(wp.pi, 0.0, 0.0))
    s = wp.clamp(q[0] / wp.pi - 1.0, 0.0, 1.0)
    w = s * s * (3.0 - 2.0 * s)
    dw = 6.0 * s * (1.0 - s) / wp.pi
    return (1.0 - w) * g + w * p + wp.vec4(dw * (p[3] - g[3]), 0.0, 0.0, 0.0)


@wp.kernel
def _sheet_kernel(
    field: wp.array3d(dtype=wp.float32),
    origin: wp.vec3,
    h: float,
    kind: int,
    k: float,
    shift: float,
    box_hi: wp.vec3,
    thicknesses: wp.array(dtype=wp.float32),
    axis: int,
    cell: float,
):
    i, j, l = wp.tid()
    p = origin + h * wp.vec3(float(i), float(j), float(l))
    q = k * p - wp.vec3(shift, shift, shift)

    if kind == 0:
        f = _gyroid(q)
    elif kind == 1:
        f = _schwartz_p(q)
    elif kind == 2:
        f = _schwartz_d(q)
    else:
        f = _gyroid_to_p(q)

    # Thickness, interpolated between cell centres.
    last = thicknesses.shape[0] - 1
    s = wp.clamp(p[axis] / cell - 0.5, 0.0, float(last))
    c = wp.min(int(s), wp.max(last - 1, 0))
    t = wp.lerp(thicknesses[c], thicknesses[wp.min(c + 1, last)], s - float(c))

    # First-order distance to the mid-surface: |f| / |grad f|.
    slope = k * wp.max(wp.length(wp.vec3(f[0], f[1], f[2])), 1.0e-3)
    sheet = wp.abs(f[3]) / slope - 0.5 * t

    # Clip to the lattice bounding box so the mesh is closed.
    d = wp.max(-p, p - box_hi)
    field[i, j, l] = wp.max(sheet, wp.max(d[0], wp.max(d[1], d[2])))


def _sheet_lattice(kind, cell, size, thicknesses, axis, voxel_size, printer_resolution, device) -> Mesh:
    """Mesh the sheet ``kind`` in the box (0, 0, 0)..``size``."""
    h = resolve_voxel_size(float(thicknesses.min()), 3.0, voxel_size, printer_resolution, cell / 32.0)
    grid = make_grid((0.0, 0.0, 0.0), size, h)
    # The D patches repeat every half period, so one cell is half a phase turn.
    k, shift = (math.pi / cell, 0.25 * math.pi) if kind == _SCHWARTZ_D else (2.0 * math.pi / cell, 0.0)

    def build(dev):
        field = wp.empty(grid.shape, dtype=wp.float32, device=dev)
        wp.launch(
            _sheet_kernel,
            dim=grid.shape,
            inputs=[
                field, wp.vec3(*grid.origin), h, kind, k, shift, wp.vec3(*size),
                wp.array(thicknesses.astype(np.float32), dtype=wp.float32, device=dev), axis, cell,
            ],
            device=dev,
        )
        return extract_mesh(field, grid.origin, grid.upper)

    return run_on_device(build, device)


def _cubic_cells(kind, unit_cell_size, min_thickness, max_thickness, N, direction, rule, kw) -> Mesh:
    if direction not in _AXES:
        raise ValueError(f"Direction {direction} does not exist. The acceptable directions are {list(_AXES)}")
    if min(N) < 1:
        raise ValueError("Nx, Ny and Nz must be at least 1")
    if unit_cell_size <= 0:
        raise ValueError("unit_cell_size must be positive")
    axis = _AXES[direction]
    thicknesses = sheet_thicknesses(min_thickness, max_thickness, N[axis], rule)
    cell = float(unit_cell_size)
    return _sheet_lattice(kind, cell, tuple(n * cell for n in N), thicknesses, axis, **kw)


def gyroid_heterogeneous_lattice(
    unit_cell_size: float, min_thickness: float, max_thickness: float,
    Nx: int, Ny: int, Nz: int,
    direction: str = "z", rule: str = "linear", *,
    voxel_size: float | None = None, printer_resolution: float | None = None, device: str | None = None,
) -> Mesh:
    """Gyroid sheets with thickness graded along ``direction``."""
    kw = dict(voxel_size=voxel_size, printer_resolution=printer_resolution, device=device)
    return _cubic_cells(_GYROID, unit_cell_size, min_thickness, max_thickness, (Nx, Ny, Nz), direction, rule, kw)


def gyroid_homogeneous_lattice(
    unit_cell_size: float, thickness: float, Nx: int, Ny: int, Nz: int, **kwargs
) -> Mesh:
    """Gyroid sheets of constant ``thickness``."""
    return gyroid_heterogeneous_lattice(unit_cell_size, thickness, thickness, Nx, Ny, Nz, **kwargs)


def schwartz_p_heterogeneous_lattice(
    unit_cell_size: float, min_thickness: float, max_thickness: float,
    Nx: int, Ny: int, Nz: int,
    rule: str = "linear", direction: str = "z", *,
    voxel_size: float | None = None, printer_resolution: float | None = None, device: str | None = None,
) -> Mesh:
    """Schwartz P sheets; ``rule`` is "linear", "sin" or "parabola"."""
    kw = dict(voxel_size=voxel_size, printer_resolution=printer_resolution, device=device)
    return _cubic_cells(_SCHWARTZ_P, unit_cell_size, min_thickness, max_thickness, (Nx, Ny, Nz), direction, rule, kw)


def schwartz_d_heterogeneous_lattice(
    unit_cell_size: float, min_thickness: float, max_thickness: float,
    Nx: int, Ny: int, Nz: int,
    rule: str = "linear", direction: str = "z", *,
    voxel_size: float | None = None, printer_resolution: float | None = None, device: str | None = None,
) -> Mesh:
    """Schwartz D sheets; ``rule`` is "linear", "sin" or "parabola"."""
    kw = dict(voxel_size=voxel_size, printer_resolution=printer_resolution, device=device)
    return _cubic_cells(_SCHWARTZ_D, unit_cell_size, min_thickness, max_thickness, (Nx, Ny, Nz), direction, rule, kw)


def transition_layer(
    min_thickness: float, max_thickness: float, unit_cell_size: float,
    size_1: int, size_2: int,
    direction: str = "X+", rule: str = "linear", *,
    voxel_size: float | None = None, printer_resolution: float | None = None, device: str | None = None,
) -> Mesh:
    """Layer that goes from a gyroid to a Schwartz P surface along ``direction``.

    The layer is 1.5 cells deep: half a cell of gyroid, half a cell of smooth
    blend, half a cell of Schwartz P. It spans ``size_1`` by ``size_2`` cells
    across, with thickness graded over ``size_2``. Unlike the B-rep version,
    which returns three separate parts, this is one connected mesh with its
    corner at the origin.
    """
    if len(direction) != 2 or direction[0] not in "XYZ" or direction[1] not in "+-":
        raise ValueError(f"Direction {direction} does not exist. Use X+, X-, Y+, Y-, Z+ or Z-")
    if min(size_1, size_2) < 1 or unit_cell_size <= 0:
        raise ValueError("size_1, size_2 and unit_cell_size must be positive")
    cell = float(unit_cell_size)
    size = (1.5 * cell, size_1 * cell, size_2 * cell)
    mesh = _sheet_lattice(
        _GYROID_TO_P, cell, size, sheet_thicknesses(min_thickness, max_thickness, size_2, rule), 2,
        voxel_size, printer_resolution, device,
    )
    v, f = mesh.vertices, mesh.faces
    if direction[1] == "-":
        # Half turn about the second axis: flips the layer without mirroring it.
        v = np.stack([size[0] - v[:, 0], size[1] - v[:, 1], v[:, 2]], axis=1)
    # Cyclic permutation x -> y -> z keeps the orientation.
    v = np.roll(v, "XYZ".index(direction[0]), axis=1)
    return Mesh(np.ascontiguousarray(v), f)
