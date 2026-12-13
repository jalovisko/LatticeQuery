"""Beam lattices of lq.topologies as implicit fields.

Every function takes the same arguments as its CadQuery namesake and returns a
:class:`~lq.implicit.mesh.Mesh`. They also accept ``voxel_size``,
``printer_resolution`` and ``device``, see :func:`lq.implicit.beam_lattice`.
"""

from __future__ import annotations

import itertools
import math

import numpy as np

from ._grading import beam_sizes
from .beams import beam_lattice
from .mesh import Mesh

# ---------------------------------------------------------------------------
# Unit cells: (S, 2, 3) struts and (M, 3) nodes in a cell of size 1
# ---------------------------------------------------------------------------

_CORNERS = [np.array(c, float) for c in itertools.product((0, 1), repeat=3)]
_CUBE_EDGES = [(p, q) for p, q in itertools.combinations(_CORNERS, 2) if np.abs(p - q).sum() == 1]
_Z_EDGES = [(p, q) for p, q in _CUBE_EDGES if p[2] != q[2]]
_SPACE_DIAGONALS = [(p, q) for p, q in itertools.combinations(_CORNERS, 2) if np.abs(p - q).sum() == 3]
_FACE_DIAGONALS = [(p, q) for p, q in itertools.combinations(_CORNERS, 2) if np.abs(p - q).sum() == 2]
_SIDE_DIAGONALS = [(p, q) for p, q in _FACE_DIAGONALS if p[2] != q[2]]
_TOP_BOTTOM_DIAGONALS = [(p, q) for p, q in _FACE_DIAGONALS if p[2] == q[2]]
_SIDE_CENTRES = [(0.5, 0, 0.5), (1, 0.5, 0.5), (0.5, 1, 0.5), (0, 0.5, 0.5)]
_TOP_BOTTOM_CENTRES = [(0.5, 0.5, 0), (0.5, 0.5, 1)]


def _cell(struts, nodes):
    return np.array(struts, float).reshape(-1, 2, 3), np.array(nodes, float).reshape(-1, 3)


def _join_nearest(nodes, length):
    """Struts between all pairs of nodes that are ``length`` apart."""
    return [(p, q) for p, q in itertools.combinations(nodes, 2)
            if abs(np.linalg.norm(np.subtract(p, q)) - length) < 1e-6]


def _bcc_cell(topology):
    struts = _SPACE_DIAGONALS + (_Z_EDGES if topology == "bccz" else [])
    return _cell(struts, _CORNERS + [(0.5, 0.5, 0.5)])


def _fcc_cell(type):
    struts, nodes = list(_SIDE_DIAGONALS), _CORNERS + _SIDE_CENTRES
    if type in ("fccz", "sfccz"):
        struts += _Z_EDGES
    if type in ("fcc", "fccz"):
        struts += _TOP_BOTTOM_DIAGONALS
        nodes = nodes + _TOP_BOTTOM_CENTRES
    return _cell(struts, nodes)


def _fbcc_cell(type):
    struts, nodes = _SPACE_DIAGONALS + _SIDE_DIAGONALS, _CORNERS + _SIDE_CENTRES
    if type == "sfbccz":
        struts = struts + _Z_EDGES
    if type == "fbcc":
        struts = struts + _TOP_BOTTOM_DIAGONALS
        nodes = nodes + _TOP_BOTTOM_CENTRES
    return _cell(struts, nodes)


def _cubic_cell():
    return _cell(_CUBE_EDGES, _CORNERS)


def _diamond_cell():
    levels = [
        [(1, 0), (0.5, 0.5), (0, 1)],
        [(0.75, 0.25), (0.25, 0.75)],
        [(0.5, 0), (1, 0.5), (0.5, 1), (0, 0.5)],
        [(0.25, 0.25), (0.75, 0.75)],
        [(0, 0), (0.5, 0.5), (1, 1)],
    ]
    nodes = [(x, y, 0.25 * k) for k, level in enumerate(levels) for x, y in level]
    return _cell(_join_nearest(nodes, 0.25 * math.sqrt(3)), nodes)


def _inward(corner, axis, d):
    """``corner`` moved by ``d`` into the cell along ``axis``."""
    p = corner.copy()
    p[axis] += d if p[axis] == 0 else -d
    return p


def _tcubic_cell(truncation):
    d = 0.5 * truncation
    struts = [(_inward(p, i, d), _inward(q, i, d))
              for p, q in _CUBE_EDGES for i in [int(np.argmax(np.abs(p - q)))]]
    nodes = []
    for c in _CORNERS:
        triangle = [_inward(c, i, d) for i in range(3)]
        nodes += triangle
        struts += itertools.combinations(triangle, 2)
    return _cell(struts, nodes)


def _rco_cell(truncation):
    d = 0.5 * truncation
    # One vertex per corner and face: moved inward along the two face axes.
    vertex = lambda c, n: _inward(_inward(c, (n + 1) % 3, d), (n + 2) % 3, d)
    struts, nodes = [], []
    for c in _CORNERS:
        triangle = [vertex(c, n) for n in range(3)]
        nodes += triangle
        struts += itertools.combinations(triangle, 2)
    for p, q in _CUBE_EDGES:
        i = int(np.argmax(np.abs(p - q)))
        struts += [(vertex(p, n), vertex(q, n)) for n in range(3) if n != i]
    return _cell(struts, nodes)


def _tco_cell():
    side = 1 / (1 + 2 * math.sqrt(2))
    t = side / math.sqrt(2)
    octagon = [(t, 2 * t), (2 * t, t)]
    octagon = {(x, y) for u, v in octagon for x in (u, 1 - u) for y in (v, 1 - v)}
    nodes = [np.insert(np.array(uv), n, w) for n in range(3) for w in (0.0, 1.0) for uv in sorted(octagon)]
    return _cell(_join_nearest(nodes, side), nodes)


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------

def _tile(cell_of, index, unit_cell_size, strut_radii, node_diameters, kw, offset=(0, 0, 0), matrix=None) -> Mesh:
    """Place unit cells at the integer positions ``index`` (C, 3).

    ``cell_of`` is a unit cell, or a function from cell number to unit cell.
    """
    if unit_cell_size <= 0:
        raise ValueError("unit_cell_size must be positive")
    if len(index) == 0:
        raise ValueError("The lattice has no unit cells")
    struts, nodes, rs, rn = [], [], [], []
    if callable(cell_of):
        groups = [(cell_of(c), np.array([c])) for c in range(len(index))]
    else:
        groups = [(cell_of, np.arange(len(index)))]
    for (s, n), cells in groups:
        struts.append((index[cells][:, None, None] + s).reshape(-1, 2, 3))
        nodes.append((index[cells][:, None] + n).reshape(-1, 3))
        rs.append(np.repeat(strut_radii[cells], len(s)))
        rn.append(np.repeat(0.5 * node_diameters[cells], len(n)))
    struts = np.concatenate(struts) * unit_cell_size
    nodes = np.concatenate(nodes) * unit_cell_size
    if matrix is not None:
        struts, nodes = struts @ matrix.T, nodes @ matrix.T
    offset = np.asarray(offset, float)
    return beam_lattice(struts + offset, np.concatenate(rs), nodes + offset, np.concatenate(rn), **kw)


def _cells(Nx, Ny, Nz):
    if min(Nx, Ny, Nz) < 1:
        raise ValueError("Nx, Ny and Nz must be at least 1")
    return np.stack(np.meshgrid(*(np.arange(n) for n in (Nx, Ny, Nz)), indexing="ij"), axis=-1).reshape(-1, 3)


def _check(value, allowed):
    if value not in allowed:
        raise TypeError(f"The type '{value}' does not exist! The acceptable types are {list(allowed)}")


def _graded(cell, unit_cell_size, strut_diameters, node_diameters, N, rule, kw, **placement) -> Mesh:
    """Lattice of identical cells with beam sizes graded along Z."""
    index = _cells(*N)
    radii = beam_sizes(strut_diameters[0] / 2, strut_diameters[1] / 2, N[2], rule)
    nodes = beam_sizes(*node_diameters, N[2], rule, "node diameter")
    k = index[:, 2]
    return _tile(cell, index, unit_cell_size, radii[k], nodes[k], kw, **placement)


def _rotation(degrees):
    """Rotation matrix of cq.Workplane.transformed(rotate=degrees)."""
    (cx, cy, cz), (sx, sy, sz) = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return (np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
            @ np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
            @ np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]]))


# ---------------------------------------------------------------------------
# Public lattices
# ---------------------------------------------------------------------------

def bcc_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, topology="bcc", rule="linear", position=(0, 0, 0), rotation=(0, 0, 0), **kwargs,
) -> Mesh:
    """Body-centred cubic lattice, graded along Z."""
    _check(topology, ("bcc", "bccz", "sbcc", "sbccz"))
    return _graded(
        _bcc_cell(topology), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
        offset=position, matrix=_rotation(rotation),
    )


def fcc_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, type="fcc", rule="linear", **kwargs,
) -> Mesh:
    """Face-centred cubic lattice, graded along Z. Round struts only."""
    _check(type, ("fcc", "fccz", "sfcc", "sfccz"))
    return _graded(
        _fcc_cell(type), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
    )


def fbcc_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, type="fbcc", rule="linear", **kwargs,
) -> Mesh:
    """Face- and body-centred cubic lattice, graded along Z."""
    _check(type, ("fbcc", "sfbcc", "sfbccz"))
    return _graded(
        _fbcc_cell(type), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
    )


def cubic_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, type="cubic", rule="linear", **kwargs,
) -> Mesh:
    """Simple cubic lattice, graded along Z."""
    return _graded(
        _cubic_cell(), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
    )


def diamond_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, rule="linear", **kwargs,
) -> Mesh:
    """Diamond lattice, graded along Z."""
    return _graded(
        _diamond_cell(), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
    )


def tco_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, rule="linear", **kwargs,
) -> Mesh:
    """Truncated cuboctahedron lattice, graded along Z."""
    return _graded(
        _tco_cell(), unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz), rule, kwargs,
    )


def _truncated(
    cell, unit_cell_size, strut_diameters, node_diameters, N, truncations, rule, axis, kw,
) -> Mesh:
    index = _cells(*N)
    if rule == "linear_truncation":  # only the truncation varies
        strut_diameters, node_diameters, rule = strut_diameters[:1] * 2, node_diameters[:1] * 2, "linear"
    radii = beam_sizes(strut_diameters[0] / 2, strut_diameters[1] / 2, N[axis], rule)
    nodes = beam_sizes(*node_diameters, N[axis], rule, "node diameter")
    layers = [cell(t) for t in truncations]
    d = index[:, axis]
    return _tile(lambda c: layers[index[c, 2]], index, unit_cell_size, radii[d], nodes[d], kw)


def _check_truncation(*values):
    if not all(0 <= v <= 1 for v in values):
        raise ValueError("The truncation should take values from 0 to 1")


def tcubic_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, min_truncation, max_truncation, rule="linear", direction="X", truncation="linear", **kwargs,
) -> Mesh:
    """Truncated cubic lattice.

    Beam sizes are graded along ``direction``, truncation along Z. Use
    ``rule="linear_truncation"`` to keep the beam sizes at their minimum.
    """
    _check_truncation(min_truncation, max_truncation)
    if direction not in ("X", "Y", "Z"):
        raise ValueError(f"Direction {direction} does not exist. The acceptable directions are X, Y, Z")
    if truncation != "linear":
        raise ValueError(f"Truncation rule '{truncation}' does not exist. The only one is linear")
    return _truncated(
        _tcubic_cell, unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz),
        np.linspace(min_truncation, max_truncation, Nz), rule, "XYZ".index(direction), kwargs,
    )


def rco_heterogeneous_lattice(
    unit_cell_size, min_strut_diameter, max_strut_diameter, min_node_diameter, max_node_diameter,
    Nx, Ny, Nz, min_truncation, max_truncation, rule="linear", **kwargs,
) -> Mesh:
    """Rhombicuboctahedron lattice.

    With ``rule="linear_truncation"`` the truncation varies along Z and the
    beam sizes stay at their minimum; otherwise the beam sizes vary and the
    truncation stays at ``min_truncation``.
    """
    _check_truncation(min_truncation, max_truncation)
    last = max_truncation if rule == "linear_truncation" else min_truncation
    return _truncated(
        _rco_cell, unit_cell_size, (min_strut_diameter, max_strut_diameter),
        (min_node_diameter, max_node_diameter), (Nx, Ny, Nz),
        np.linspace(min_truncation, last, Nz), rule, 2, kwargs,
    )


def fcc_martensite(
    unit_cell_size, strut_diameter, node_diameter, Ny, Nz, uc_break, **kwargs,
) -> Mesh:
    """FCC lattice with a 45 degree martensite-like boundary."""
    if uc_break < 1:
        raise ValueError("The value of the beginning of the break should be at least 1")
    index = _cells(Nz + uc_break - 1, Ny, Nz)
    index = index[index[:, 2] < index[:, 0]]
    n = np.ones(len(index))
    return _tile(_fcc_cell("fcc"), index, unit_cell_size, 0.5 * strut_diameter * n, node_diameter * n, kwargs)


def cylinder(
    z_uc, angle_uc_size, z_uz_size, r_uz_size, min_thickness, max_thickness, inner_radius, outer_radius,
    **kwargs,
) -> Mesh:
    """Conformal cylindrical lattice around the Y axis.

    As in lq.topologies.conformal, the thicknesses are strut radii. The
    rings, radial and axial struts come as one mesh instead of three parts.
    """
    rings = np.arange(inner_radius, outer_radius + 1, r_uz_size)
    step = (max_thickness - min_thickness) / ((outer_radius - inner_radius) / r_uz_size)
    phis = np.radians(np.arange(0, 360, angle_uc_size))
    heights = np.arange(z_uc + 1) * z_uz_size
    point = lambda r, phi, y: np.stack(np.broadcast_arrays(r * np.sin(phi), y, r * np.cos(phi)), axis=-1)

    struts, radii = [], []
    for n, r in enumerate(rings):
        t = min_thickness + n * step
        # Rings as polylines that stay within 2% of the strut radius.
        sides = max(16, math.ceil(math.pi / math.acos(max(1 - 0.02 * t / r, 0))))
        arc = np.linspace(0, 2 * math.pi, sides + 1)
        parts = [np.stack([point(r, arc[:-1], y), point(r, arc[1:], y)], axis=1) for y in heights]
        parts.append(np.stack([point(r, phis, 0.0), point(r, phis, heights[-1])], axis=1))
        if r < outer_radius:
            parts += [np.stack([point(r, phis, y), point(r + r_uz_size, phis, y)], axis=1) for y in heights]
        parts = np.concatenate(parts)
        struts.append(parts)
        radii.append(np.full(len(parts), t))
    return beam_lattice(np.concatenate(struts), np.concatenate(radii), **kwargs)
