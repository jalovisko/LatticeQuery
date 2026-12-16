"""Voxelised periodic unit cells for homogenization.

Each function returns the solid volume fraction of every voxel of an
N x N x N grid covering one periodic cell, estimated by sampling every voxel
at s x s x s points. The TPMS fields use the same formulas as lq.implicit.
"""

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
