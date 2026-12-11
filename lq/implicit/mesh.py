"""Triangle mesh container, iso-surface extraction and STL export.

This module deliberately has no CadQuery or Qt dependency.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import warp as wp
import warp.geometry


@dataclass
class Mesh:
    """An indexed triangle mesh.

    Attributes:
        vertices: (V, 3) float32 array of vertex positions.
        faces: (F, 3) int32 array of vertex indices, counter-clockwise when
            seen from outside (outward normals).
    """

    vertices: np.ndarray
    faces: np.ndarray

    @property
    def n_triangles(self) -> int:
        return int(self.faces.shape[0])

    def volume(self) -> float:
        """Signed enclosed volume (positive for outward-oriented closed meshes)."""
        v = self.vertices.astype(np.float64)
        a, b, c = v[self.faces[:, 0]], v[self.faces[:, 1]], v[self.faces[:, 2]]
        return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)

    def bounds(self) -> tuple[np.ndarray, np.ndarray]:
        return self.vertices.min(axis=0), self.vertices.max(axis=0)

    def is_watertight(self) -> bool:
        """True if every edge is shared by exactly two triangles."""
        f = self.faces
        edges = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
        edges.sort(axis=1)
        _, counts = np.unique(edges, axis=0, return_counts=True)
        return bool(np.all(counts == 2))

    def write_stl(self, path: str | Path, chunk: int = 1_000_000) -> None:
        """Write the mesh as a binary STL file, ``chunk`` triangles at a time."""
        record = np.dtype([("normal", "<f4", (3,)), ("tri", "<f4", (3, 3)), ("attr", "<u2")])
        with open(path, "wb") as fh:
            fh.write(b"LatticeQuery implicit mesh".ljust(80, b"\0"))
            fh.write(np.uint32(self.n_triangles).tobytes())
            for start in range(0, self.n_triangles, chunk):
                tri = self.vertices[self.faces[start:start + chunk]]  # (n, 3, 3)
                n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
                norm = np.linalg.norm(n, axis=1, keepdims=True)
                data = np.zeros(len(tri), dtype=record)
                data["normal"] = np.divide(n, norm, out=np.zeros_like(n), where=norm > 0)
                data["tri"] = tri
                fh.write(data.tobytes())


def extract_mesh(field: wp.array3d, lower: tuple, upper: tuple, threshold: float = 0.0) -> Mesh:
    """Run marching cubes on ``field`` (on its device) and return a host mesh.

    The solid is the region where ``field < threshold``. Warp's marching
    cubes then winds triangles counter-clockwise seen from outside, so the
    normals point outward (checked in tests/test_implicit.py).
    """
    verts, indices = wp.geometry.IsoSurfaceMarchingCubes.extract(
        field, threshold, lower=wp.vec3(*lower), upper=wp.vec3(*upper)
    )
    return Mesh(verts.numpy(), indices.numpy().reshape(-1, 3))
