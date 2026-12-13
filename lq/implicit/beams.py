"""Beam lattices evaluated as the distance to the nearest strut or node."""

from __future__ import annotations

import numpy as np
import warp as wp

from ._device import run_on_device
from ._grid import make_grid, resolve_voxel_size
from .mesh import Mesh, extract_mesh

_BIN = 8  # grid nodes per bin edge


@wp.kernel
def _beam_kernel(
    field: wp.array3d(dtype=wp.float32),
    origin: wp.vec3,
    h: float,
    band: float,
    bins: wp.vec3i,
    bin_start: wp.array(dtype=wp.int32),
    bin_items: wp.array(dtype=wp.int32),
    a: wp.array(dtype=wp.vec3),
    b: wp.array(dtype=wp.vec3),
    radius: wp.array(dtype=wp.float32),
):
    i, j, l = wp.tid()
    p = origin + h * wp.vec3(float(i), float(j), float(l))
    bin = ((i // 8) * bins[1] + j // 8) * bins[2] + l // 8
    # Anything not listed in the bin is further away than `band`.
    d = band
    for n in range(bin_start[bin], bin_start[bin + 1]):
        s = bin_items[n]
        ab = b[s] - a[s]
        t = wp.clamp(wp.dot(p - a[s], ab) / wp.max(wp.dot(ab, ab), 1.0e-12), 0.0, 1.0)
        d = wp.min(d, wp.length(p - a[s] - t * ab) - radius[s])
    field[i, j, l] = d


def _segment_distance(p, a, b):
    ab = b - a
    t = np.einsum("ij,ij->i", p - a, ab) / np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-12)
    return np.linalg.norm(p - a - np.clip(t, 0, 1)[:, None] * ab, axis=1)


def _bin_segments(a, b, radius, grid, band):
    """List, for every bin of 8x8x8 nodes, the segments within ``band`` of it."""
    width = _BIN * grid.h
    origin = np.asarray(grid.origin)
    n_bins = np.array([(n + _BIN - 1) // _BIN for n in grid.shape])
    reach = (radius + band)[:, None]
    lo = np.clip(np.floor((np.minimum(a, b) - reach - origin) / width).astype(np.int64), 0, n_bins - 1)
    hi = np.clip(np.floor((np.maximum(a, b) + reach - origin) / width).astype(np.int64), 0, n_bins - 1)
    span = hi - lo + 1
    count = span.prod(axis=1)
    half_diagonal = 0.5 * np.sqrt(3.0) * width

    keys, items = [], []
    # Work through the segments in groups to bound the temporary arrays.
    group = np.cumsum(count) // 4_000_000
    for g in np.unique(group):
        ids = np.nonzero(group == g)[0]
        seg = np.repeat(ids, count[ids])
        local = np.arange(len(seg)) - np.repeat(np.cumsum(count[ids]) - count[ids], count[ids])
        sy, sz = span[seg, 1], span[seg, 2]
        idx = lo[seg] + np.stack([local // (sy * sz), local // sz % sy, local % sz], axis=1)
        centre = origin + (idx + 0.5) * width
        near = _segment_distance(centre, a[seg], b[seg]) <= radius[seg] + band + half_diagonal
        idx, seg = idx[near], seg[near]
        keys.append((idx[:, 0] * n_bins[1] + idx[:, 1]) * n_bins[2] + idx[:, 2])
        items.append(seg)
    keys, items = np.concatenate(keys), np.concatenate(items)
    order = np.argsort(keys, kind="stable")
    start = np.concatenate([[0], np.cumsum(np.bincount(keys, minlength=int(n_bins.prod())))])
    return n_bins, start.astype(np.int32), items[order].astype(np.int32)


def _merge_duplicates(a, b, radius, tol):
    """Merge segments shared by neighbouring cells, keeping the largest radius."""
    ka, kb = np.round(a / tol).astype(np.int64), np.round(b / tol).astype(np.int64)
    diff = ka - kb
    first = np.where(diff[:, 0] != 0, diff[:, 0], np.where(diff[:, 1] != 0, diff[:, 1], diff[:, 2]))
    swap = (first > 0)[:, None]
    key = np.concatenate([np.where(swap, kb, ka), np.where(swap, ka, kb)], axis=1)
    _, index, inverse = np.unique(key, axis=0, return_index=True, return_inverse=True)
    merged = np.zeros(len(index))
    np.maximum.at(merged, inverse.reshape(-1), radius)
    return a[index], b[index], merged


def beam_lattice(
    struts, strut_radii, nodes=None, node_radii=None, *,
    voxel_size: float | None = None, printer_resolution: float | None = None, device: str | None = None,
) -> Mesh:
    """Mesh the union of round struts and spherical nodes.

    Use this directly for custom or irregular lattices (e.g. Voronoi).

    Args:
        struts: (N, 2, 3) start and end points.
        strut_radii: one radius, or N radii.
        nodes: (M, 3) sphere centres, optional.
        node_radii: one radius, or M radii.
        voxel_size: grid spacing. Default: thinnest strut diameter / 4.
        printer_resolution: lower limit for the default voxel size.
        device: Warp device, e.g. "cuda:0" or "cpu". Default: GPU if available.

    Strut ends are rounded, so struts always join smoothly even without nodes.
    """
    struts = np.asarray(struts, dtype=np.float64).reshape(-1, 2, 3)
    if len(struts) == 0:
        raise ValueError("The lattice has no struts")
    a, b = struts[:, 0], struts[:, 1]
    radius = np.broadcast_to(np.asarray(strut_radii, dtype=np.float64), len(a))
    thinnest = 2.0 * float(radius.min())
    if nodes is not None:
        if node_radii is None:
            raise ValueError("node_radii is required when nodes are given")
        nodes = np.asarray(nodes, dtype=np.float64).reshape(-1, 3)
        a, b = np.concatenate([a, nodes]), np.concatenate([b, nodes])
        radius = np.concatenate([radius, np.broadcast_to(np.asarray(node_radii, dtype=np.float64), len(nodes))])
    if not np.all(radius > 0):
        raise ValueError("Strut and node sizes must be positive")

    h = resolve_voxel_size(thinnest, 4.0, voxel_size, printer_resolution)
    a, b, radius = _merge_duplicates(a, b, radius, 1e-3 * h)
    reach = radius[:, None]
    grid = make_grid((np.minimum(a, b) - reach).min(axis=0), (np.maximum(a, b) + reach).max(axis=0), h)
    band = 2.0 * h
    n_bins, start, items = _bin_segments(a, b, radius, grid, band)

    def build(dev):
        field = wp.empty(grid.shape, dtype=wp.float32, device=dev)
        wp.launch(
            _beam_kernel,
            dim=grid.shape,
            inputs=[
                field, wp.vec3(*grid.origin), h, band, wp.vec3i(*(int(n) for n in n_bins)),
                wp.array(start, dtype=wp.int32, device=dev),
                wp.array(items, dtype=wp.int32, device=dev),
                wp.array(a.astype(np.float32), dtype=wp.vec3, device=dev),
                wp.array(b.astype(np.float32), dtype=wp.vec3, device=dev),
                wp.array(radius.astype(np.float32), dtype=wp.float32, device=dev),
            ],
            device=dev,
        )
        return extract_mesh(field, grid.origin, grid.upper)

    return run_on_device(build, device)
