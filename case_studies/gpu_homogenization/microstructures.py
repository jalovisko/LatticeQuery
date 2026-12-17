"""Voxelised periodic unit cells for homogenization.

Each function returns the solid volume fraction of every voxel of an
N x N x N grid covering one periodic cell, estimated by sampling every voxel
at s x s x s points. The TPMS fields use the same formulas as lq.implicit, and
the beam cells use its unit-cell definitions (struts and nodes).
"""

import itertools

import numpy as np


def _points(n, sub):
    """Sample coordinates in [0, 1), shape (n*sub,), voxel-major."""
    return (np.arange(n * sub) + 0.5) / (n * sub)


def _average(inside, n, sub):
    return inside.reshape(n, sub, n, sub, n, sub).mean(axis=(1, 3, 5))


def gyroid_sheet(n, thickness, sub=2):
    """Gyroid sheet of total ``thickness`` (relative to the cell size)."""
    t = 2 * np.pi * _points(n, sub)
    x, y, z = np.meshgrid(t, t, t, indexing="ij", sparse=True)
    sx, sy, sz, cx, cy, cz = np.sin(x), np.sin(y), np.sin(z), np.cos(x), np.cos(y), np.cos(z)
    g = sx * cy - sy * cz + sz * cx
    grad = np.sqrt((cx * cy - sz * sx) ** 2 + (sx * sy + cy * cz) ** 2 + (sy * sz + cz * cx) ** 2)
    distance = np.abs(g) / (2 * np.pi * np.maximum(grad, 1e-3))
    return _average(distance < 0.5 * thickness, n, sub)


def schwartz_p_sheet(n, thickness, sub=2):
    """Schwartz P sheet of total ``thickness`` (relative to the cell size)."""
    t = 2 * np.pi * _points(n, sub)
    x, y, z = np.meshgrid(t, t, t, indexing="ij", sparse=True)
    g = np.cos(x) + np.cos(y) + np.cos(z)
    grad = np.sqrt(np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(z) ** 2)
    distance = np.abs(g) / (2 * np.pi * np.maximum(grad, 1e-3))
    return _average(distance < 0.5 * thickness, n, sub)


def schwartz_d_sheet(n, thickness, sub=2):
    """Schwartz D sheet of total ``thickness``, phased as in lq.implicit."""
    t = np.pi * _points(n, sub) - 0.25 * np.pi
    x, y, z = np.meshgrid(t, t, t, indexing="ij", sparse=True)
    sx, sy, sz, cx, cy, cz = np.sin(x), np.sin(y), np.sin(z), np.cos(x), np.cos(y), np.cos(z)
    g = sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz
    grad = np.sqrt((cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz) ** 2
                   + (sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz) ** 2
                   + (sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz) ** 2)
    distance = np.abs(g) / (np.pi * np.maximum(grad, 1e-3))
    return _average(distance < 0.5 * thickness, n, sub)


def beam_cell(struts, strut_radius, nodes=(), node_radius=0.0, n=49, sub=2, xp=np):
    """Periodic cell of round struts and spherical nodes, given in a unit cube.

    Struts and nodes of the 26 neighbouring cells are included, so material
    that crosses the cell boundary is accounted for.
    """
    struts = np.asarray(struts, float).reshape(-1, 2, 3)
    nodes = np.asarray(nodes, float).reshape(-1, 3)
    shifts = np.array(list(itertools.product((-1, 0, 1), repeat=3)), float)
    segments = []  # (a, b, radius)
    for a, b in struts:
        segments += [(a + d, b + d, strut_radius) for d in shifts]
    for c in nodes:
        segments += [(c + d, c + d, node_radius) for d in shifts]
    # Keep only what reaches into the cell.
    segments = [(a, b, r) for a, b, r in segments
                if np.all(np.minimum(a, b) - r <= 1) and np.all(np.maximum(a, b) + r >= 0)]
    # Merge duplicates (struts shared by neighbouring cells).
    unique = {}
    for a, b, r in segments:
        key = tuple(np.round(np.concatenate(sorted([a, b], key=tuple)), 9))
        unique[key] = (max(unique.get(key, (0.0,))[0], r), a, b)
    t = xp.asarray(_points(n, sub))
    p = xp.stack(xp.meshgrid(t, t, t, indexing="ij"), axis=-1)
    inside = xp.zeros(p.shape[:3], bool)
    for r, a, b in unique.values():
        a, ab = xp.asarray(a), xp.asarray(b - a)
        length2 = float(ab @ ab)
        if length2 > 0:
            s = xp.clip(((p - a) @ ab) / length2, 0, 1)
            d = p - a - s[..., None] * ab
        else:
            d = p - a
        inside |= (d * d).sum(axis=-1) < r * r
    phi = _average(inside, n, sub)
    return phi.get() if hasattr(phi, "get") else phi


def simple_cubic(n, radius, sub=2):
    """Struts of ``radius`` (relative to the cell) along x, y and z through the centre."""
    t = _points(n, sub) - 0.5
    x, y, z = np.meshgrid(t, t, t, indexing="ij", sparse=True)
    r2 = radius ** 2
    inside = (y ** 2 + z ** 2 < r2) | (x ** 2 + z ** 2 < r2) | (x ** 2 + y ** 2 < r2)
    return _average(inside, n, sub)


def laminate(n, solid_fraction):
    """Solid layer normal to z, an exact number of voxels thick."""
    phi = np.zeros((n, n, n))
    phi[:, :, : round(solid_fraction * n)] = 1.0
    return phi
