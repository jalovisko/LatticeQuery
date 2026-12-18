"""Periodic signed fields of lattice unit cells (cell size 1, negative inside).

Each constructor returns ``f(points) -> values`` for points of shape (N, 3).
The geometry is the same as in ../gpu_homogenization/microstructures.py and
lq.implicit, so the results can be compared directly.
"""

import itertools
import sys
from pathlib import Path

import numpy as np

from fem import default_xp

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # repository root, for lq


def _trig(p, k, phase=0.0):
    a = k * p.T + phase
    return (*np.sin(a), *np.cos(a))


def _sheet(g, grad2, k, thickness):
    return np.abs(g) / (k * np.maximum(np.sqrt(grad2), 1e-3)) - 0.5 * thickness


def gyroid(thickness):
    def f(p):
        sx, sy, sz, cx, cy, cz = _trig(p, 2 * np.pi)
        grad2 = (cx * cy - sz * sx) ** 2 + (sx * sy + cy * cz) ** 2 + (sy * sz + cz * cx) ** 2
        return _sheet(sx * cy - sy * cz + sz * cx, grad2, 2 * np.pi, thickness)
    return f


def schwartz_p(thickness):
    def f(p):
        sx, sy, sz, cx, cy, cz = _trig(p, 2 * np.pi)
        return _sheet(cx + cy + cz, sx ** 2 + sy ** 2 + sz ** 2, 2 * np.pi, thickness)
    return f


def schwartz_d(thickness):
    def f(p):
        sx, sy, sz, cx, cy, cz = _trig(p, np.pi, -0.25 * np.pi)
        g = sx * sy * sz + sx * cy * cz + cx * sy * cz + cx * cy * sz
        grad2 = ((cx * sy * sz + cx * cy * cz - sx * sy * cz - sx * cy * sz) ** 2
                 + (sx * cy * sz - sx * sy * cz + cx * cy * cz - cx * sy * sz) ** 2
                 + (sx * sy * cz - sx * cy * sz - cx * sy * sz + cx * cy * cz) ** 2)
        return _sheet(g, grad2, np.pi, thickness)
    return f


def beams(struts, radius, nodes=(), node_radius=0.0, blend=0.0):
    """Union of round struts and spherical nodes, with all periodic images.

    ``blend`` > 0 rounds the joints with a smooth union, -b log(sum exp(-d/b)).
    It adds a little material: where m surfaces coincide, they move out by
    b log(m).
    """
    struts = np.asarray(struts, float).reshape(-1, 2, 3)
    nodes = np.asarray(nodes, float).reshape(-1, 3)
    items = [(a, b, radius) for a, b in struts] + [(c, c, node_radius) for c in nodes]
    unique = {}
    margin = 0.1  # keep the field correct a little beyond the cell's material
    for a, b, r in items:
        for d in itertools.product((-1, 0, 1), repeat=3):
            p, q = sorted([a + d, b + d], key=tuple)
            reach = r + margin
            if np.all(np.minimum(p, q) - reach <= 1) and np.all(np.maximum(p, q) + reach >= 0):
                unique[tuple(np.round([*p, *q, r], 9))] = (p, q, r)

    A, B, R = (np.array(v) for v in zip(*unique.values()))
    AB = B - A
    L2 = np.maximum((AB * AB).sum(1), 1e-300)

    def evaluate(x, xp):
        a, ab, l2, r = (xp.asarray(v) for v in (A, AB, L2, R))
        d = x[:, None] - a
        s = xp.clip((d * ab).sum(2) / l2, 0, 1)
        d -= s[:, :, None] * ab
        d = xp.sqrt((d * d).sum(2)) - r
        return -blend * xp.log(xp.exp(-d / blend).sum(1)) if blend > 0 else d.min(1)

    def f(points):
        x = np.asarray(points) % 1.0
        xp = default_xp() if len(x) > 2000 else np
        out = np.empty(len(x))
        for k in range(0, len(x), 200_000):
            v = evaluate(xp.asarray(x[k:k + 200_000]), xp)
            out[k:k + 200_000] = v.get() if hasattr(v, "get") else v
        return out
    return f


def lattice(name, radius, node_radius, blend=0.0):
    """A LatticeQuery beam topology: 'bcc', 'fcc', 'diamond', 'cubic'..."""
    import lq.implicit.cells as lqc
    cell = {"cubic": lqc._cubic_cell, "diamond": lqc._diamond_cell, "tco": lqc._tco_cell,
            "bcc": lambda: lqc._bcc_cell("bcc"), "bccz": lambda: lqc._bcc_cell("bccz"),
            "fcc": lambda: lqc._fcc_cell("fcc"), "fccz": lambda: lqc._fcc_cell("fccz"),
            "fbcc": lambda: lqc._fbcc_cell("fbcc")}[name]
    struts, nodes = cell()
    return beams(struts, radius, nodes, node_radius, blend)


def rod(radius):
    """Round rod along z through the cell centre (E_z is exactly E_s * area)."""
    return lambda p: np.hypot((p[:, 0] % 1) - 0.5, (p[:, 1] % 1) - 0.5) - radius


def solid():
    return lambda p: np.full(len(p), -1.0)
