"""Periodic tetrahedral meshes of implicit unit cells, linear or quadratic.

Isosurface stuffing on a body-centred cubic background grid:

    F. Labelle, J.R. Shewchuk (2007), "Isosurface stuffing: fast tetrahedral
    meshes with good dihedral angles", ACM Trans. Graph. 26(3), 57.

Background vertices close to the surface are snapped onto it, the remaining
crossed tetrahedra are cut, and only the solid part is kept. Cut prisms are
split by the smallest-index rule rather than the paper's parity rule, so the
paper's angle guarantee does not strictly apply; `Mesh.min_dihedral` reports
the real value.

The background grid lives on a torus (opposite cell faces are the same
vertices), so the mesh is periodic by construction. It can be refined locally
(`Background.refine`), which is how sharp joints are resolved; see adapt.py. Vertices are stored once;
`Mesh.element_points` gives unwrapped coordinates of every element.

Quadratic meshes (Tet10) get mid-edge nodes, and those on the surface are
projected onto it, which gives curved elements.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

# Snap when a cut is closer to a vertex than this fraction of the edge length.
ALPHA_LONG, ALPHA_SHORT = 0.24999, 0.41189
EDGES = np.array([(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)])  # VTK order of Tet10 mid nodes
FACES = np.array([(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)])
FACE_EDGES = np.array([(0, 1, 2), (0, 4, 3), (1, 5, 4), (2, 5, 3)])  # edges of each face


@dataclass
class Mesh:
    points: np.ndarray        # (N, 3), periodic with period 1
    tets: np.ndarray          # (M, 4) or (M, 10)
    straightened: int = 0     # curved elements made straight again to stay valid
    parents: np.ndarray = None  # background tetrahedron each element was cut from

    @property
    def order(self):
        return 1 if self.tets.shape[1] == 4 else 2

    def element_points(self):
        x = self.points[self.tets]
        return x - np.round(x - x[:, :1])

    def min_dihedral(self):
        """Smallest and largest dihedral angle (degrees) of the straight tetrahedra."""
        x = self.element_points()[:, :4]
        n = []
        for i in range(4):
            a, b, c = x[:, [j for j in range(4) if j != i]].transpose(1, 0, 2)
            m = np.cross(b - a, c - a)
            m *= np.sign(np.einsum("ij,ij->i", m, a - x[:, i]))[:, None]  # outward
            n.append(m / np.linalg.norm(m, axis=1, keepdims=True))
        cos = np.stack([-np.einsum("ij,ij->i", n[i], n[j]) for i, j in EDGES])
        angles = np.degrees(np.arccos(np.clip(cos, -1, 1)))
        return angles.min(), angles.max()


def _min_image(d):
    return d - np.round(d)


def _background(n):
    """BCC grid on the unit torus: vertices, tetrahedra, and unique edges."""
    g = np.stack(np.meshgrid(*[np.arange(n)] * 3, indexing="ij"), -1).reshape(-1, 3)
    points = np.concatenate([g, g + 0.5]) / n
    corner = lambda c: np.ravel_multi_index((c % n).T, (n,) * 3)
    centre = lambda c: corner(c) + n ** 3
    unit = np.eye(3, dtype=int)
    tets = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        base = g + unit[i]  # corner of the face between cubes g and g + e_i
        ring = [base, base + unit[j], base + unit[j] + unit[k], base + unit[k]]
        for a in range(4):
            tets.append(np.stack([centre(g), centre(g + unit[i]), corner(ring[a]), corner(ring[(a + 1) % 4])], 1))
    return Background(points, np.concatenate(tets))


@dataclass
class Background:
    """Conforming periodic background tetrahedra."""

    points: np.ndarray
    tets: np.ndarray

    def refine(self, marked):
        """Bisect the ``marked`` tetrahedra (indices) at their longest edge.

        Neighbours are bisected too where needed to keep the grid conforming
        (longest-edge bisection, ties broken by vertex numbers). On the BCC
        grid this only produces a few element shapes.
        """
        points, tets = self.points, self.tets
        split = np.empty(0, np.int64)  # keys of split edges, sorted
        middle = np.empty(0, np.int64)  # and their midpoints
        new = np.unique(_longest_edges(points, tets[marked])[0])
        while True:
            if len(new):
                a, b = new >> 32, new & 0xFFFFFFFF
                ids = len(points) + np.arange(len(new))
                points = np.concatenate([points, points[a] + 0.5 * _min_image(points[b] - points[a])])
                split, middle = np.concatenate([split, new]), np.concatenate([middle, ids])
                order = np.argsort(split)
                split, middle = split[order], middle[order]
            longest, local, keys = _longest_edges(points, tets)
            affected = np.isin(keys, split).any(1)
            if not affected.any():
                break
            new = np.setdiff1d(longest[affected], split)
            if len(new):
                continue  # these must be split first
            old, e = tets[affected], EDGES[local[affected]]
            m = middle[np.searchsorted(split, longest[affected])]
            first, second = old.copy(), old.copy()
            row = np.arange(len(old))
            first[row, e[:, 1]] = m
            second[row, e[:, 0]] = m
            tets = np.concatenate([tets[~affected], first, second])
        return Background(points, tets)


def _longest_edges(points, tets):
    """Key and local index of each tetrahedron's longest edge, and all edge keys."""
    pairs = tets[:, EDGES]
    length = np.linalg.norm(_min_image(points[pairs[..., 1]] - points[pairs[..., 0]]), axis=2)
    keys = (pairs.min(2).astype(np.int64) << 32) | pairs.max(2)
    tied = length > length.max(1, keepdims=True) * (1 - 1e-9)
    local = np.where(tied, keys, -1).argmax(1)
    return keys[np.arange(len(tets)), local], local, keys


def _unique_edges(pairs, n_points):
    """Unique undirected edges and the index of each given pair among them."""
    lo, hi = np.minimum(*pairs.T), np.maximum(*pairs.T)
    keys, inverse = np.unique(lo * n_points + hi, return_inverse=True)
    return np.stack(np.divmod(keys, n_points), 1), inverse.ravel()


def _roots(f, a, d, fa, steps=40):
    """Parameter t in (0, 1) with f(a + t d) = 0, by bisection."""
    lo, hi = np.zeros(len(a)), np.ones(len(a))
    for _ in range(steps):
        t = 0.5 * (lo + hi)
        same = (f(a + t[:, None] * d) < 0) == (fa < 0)
        lo, hi = np.where(same, t, lo), np.where(same, hi, t)
    return 0.5 * (lo + hi)


def _split_prisms(p, index):
    """Split prisms (a b c | d e f, with a-d, b-e, c-f) into 3 tetrahedra.

    Returns them with ``index`` reordered to match (see `add` in mesh_cell).

    Every quadrilateral is cut from its smallest vertex index, so that
    neighbouring elements agree.
    """
    if not len(p):
        return np.empty((0, 4), int), index
    rotations = np.array([(0, 1, 2, 3, 4, 5), (1, 2, 0, 4, 5, 3), (2, 0, 1, 5, 3, 4),
                          (3, 5, 4, 0, 2, 1), (4, 3, 5, 1, 0, 2), (5, 4, 3, 2, 1, 0)])
    p = np.take_along_axis(p, rotations[p.argmin(1)], 1)
    one = np.minimum(p[:, 1], p[:, 5]) < np.minimum(p[:, 2], p[:, 4])
    A = p[one][:, [(0, 1, 2, 5), (0, 1, 5, 4), (0, 4, 5, 3)]]
    B = p[~one][:, [(0, 1, 2, 4), (0, 4, 2, 5), (0, 4, 5, 3)]]
    tets = np.concatenate([A, B]).transpose(1, 0, 2).reshape(-1, 4)
    return tets, np.concatenate([index[one], index[~one]])


def _split_pyramids(quad, apex):
    """Split pyramids (cyclic quad, apex) into 2 tetrahedra, same rule."""
    if not len(quad):
        return np.empty((0, 4), int)
    first = quad.argmin(1)[:, None]
    q = np.take_along_axis(quad, (first + np.arange(4)) % 4, 1)
    return np.concatenate([np.column_stack([q[:, [0, 1, 2]], apex]), np.column_stack([q[:, [0, 2, 3]], apex])])


def background(n):
    """Uniform background grid with ``n`` cubes per cell side."""
    if n < 4:
        raise ValueError("n must be at least 4")
    return _background(n)


def mesh_cell(f, grid, order=2):
    """Mesh the solid f < 0 of a periodic unit cell.

    ``grid`` is a `Background`, or the number of background cubes per cell
    side. Features thinner than about one cube can be missed, so use at least
    two cubes per thickness.
    """
    grid = grid if isinstance(grid, Background) else background(grid)
    points, tets = grid.points, grid.tets
    value = f(points)
    sign = np.sign(value).astype(int)
    N = len(points)
    edges, inverse = _unique_edges(tets[:, EDGES].reshape(-1, 2), N)
    lengths = np.linalg.norm(_min_image(points[edges[:, 1]] - points[edges[:, 0]]), axis=1)
    of_tet = lengths[inverse].reshape(-1, 6)
    longest = np.zeros(len(edges), bool)  # in any of its tetrahedra
    longest[inverse[(of_tet > of_tet.max(1, keepdims=True) * (1 - 1e-9)).ravel()]] = True
    shortest = np.full(N, np.inf)  # edge at each vertex
    np.minimum.at(shortest, edges.ravel(), np.repeat(lengths, 2))

    # Where the surface crosses the background edges.
    crossed = sign[edges[:, 0]] * sign[edges[:, 1]] < 0
    a, b = edges[crossed].T
    d = _min_image(points[b] - points[a])
    t = _roots(f, points[a], d, value[a])
    cut = points[a] + t[:, None] * d

    # Snap vertices to the closest cut that is too close to them.
    length = lengths[crossed]
    alpha = np.where(longest[crossed], ALPHA_LONG, ALPHA_SHORT)
    vertex = np.concatenate([a, b])
    fraction = np.concatenate([t, 1 - t])
    distance = fraction * np.tile(length, 2)
    target = np.concatenate([cut, cut])
    # The second limit only matters where the grid size changes.
    near = np.flatnonzero((fraction < np.tile(alpha, 2)) & (distance < 0.45 * shortest[vertex]))
    near = near[np.lexsort((distance[near], vertex[near]))]
    moved, first = np.unique(vertex[near], return_index=True)
    snapped = points.copy()
    snapped[moved] = target[near[first]]
    # Undo snaps that would flip or flatten a background tetrahedron.
    original = _volumes(points, tets)
    while True:
        bad = _volumes(snapped, tets) / original < 0.05
        if not bad.any():
            break
        # Only the largest move: tiny ones are harmless, and undoing them would
        # leave vertices almost on the surface, which makes slivers.
        move = np.linalg.norm(snapped - points, axis=1)[tets[bad]]
        undo = tets[bad][np.arange(len(move)), move.argmax(1)]
        snapped[undo] = points[undo]
    moved = moved[(snapped[moved] != points[moved]).any(1)]
    points = snapped
    sign[moved] = 0

    # Cut points still needed become new vertices.
    keep = sign[a] * sign[b] < 0
    cut_keys = a[keep] * N + b[keep]  # sorted, as np.unique returned them
    points = np.concatenate([points, cut[keep]])

    def cut_id(u, v):
        key = np.minimum(u, v) * N + np.maximum(u, v)
        return N + np.searchsorted(cut_keys, key)

    # Sort every tetrahedron's vertices: inside, on the surface, outside.
    tets = np.take_along_axis(tets, np.argsort(sign[tets], axis=1, kind="stable"), 1)
    s = sign[tets]
    n_in, n_out = (s < 0).sum(1), (s > 0).sum(1)
    out, parents = [], []

    def add(new, index):
        """Elements cut from tetrahedra ``index``: (len(index), 4) or k times as many."""
        out.append(new)
        parents.append(np.tile(index, len(new) // max(len(index), 1)))

    def case(i, o):
        index = np.flatnonzero((n_in == i) & (n_out == o))
        return index, tets[index].T

    whole = np.flatnonzero((n_out == 0) & (n_in > 0))
    add(tets[whole], whole)
    # All four vertices on the surface: decide by the centre.
    flat = np.flatnonzero((n_out == 0) & (n_in == 0))
    if len(flat):
        x = points[tets[flat]]
        flat = flat[f((x - np.round(x - x[:, :1])).mean(1)) < 0]
        add(tets[flat], flat)
    index, v = case(3, 1)
    add(*_split_prisms(np.stack([v[0], v[1], v[2], *(cut_id(v[i], v[3]) for i in range(3))], 1), index))
    index, v = case(2, 2)
    add(*_split_prisms(np.stack([v[0], cut_id(v[0], v[2]), cut_id(v[0], v[3]),
                                 v[1], cut_id(v[1], v[2]), cut_id(v[1], v[3])], 1), index))
    index, v = case(2, 1)
    add(_split_pyramids(np.stack([v[0], v[1], cut_id(v[1], v[3]), cut_id(v[0], v[3])], 1), v[2]), index)
    index, v = case(1, 1)
    add(np.stack([v[0], v[1], v[2], cut_id(v[0], v[3])], 1), index)
    index, v = case(1, 2)
    add(np.stack([v[0], v[1], cut_id(v[0], v[2]), cut_id(v[0], v[3])], 1), index)
    index, v = case(1, 3)
    add(np.stack([v[0], *(cut_id(v[0], v[i]) for i in (1, 2, 3))], 1), index)
    tets = np.concatenate(out)
    if not len(tets):
        raise ValueError("The cell is empty at this resolution")

    used, tets = np.unique(tets, return_inverse=True)
    mesh = Mesh(points[used], tets.reshape(-1, 4), parents=np.concatenate(parents))
    negative = _volumes(mesh.points, mesh.tets) < 0
    mesh.tets[negative] = mesh.tets[negative][:, [0, 2, 1, 3]]
    return mesh if order == 1 else _quadratic(mesh, f)


def _volumes(points, tets):
    """Signed volumes (times 6) of straight tetrahedra."""
    x = points[tets]
    x = x - np.round(x - x[:, :1])
    return np.linalg.det(x[:, 1:] - x[:, :1])


def boundary_faces(tets):
    """(element, local face) of the faces that belong to one element only."""
    faces = np.sort(tets[:, :4][:, FACES].reshape(-1, 3), axis=1)
    _, index, count = np.unique(faces, axis=0, return_index=True, return_counts=True)
    if count.max() > 2:
        raise RuntimeError("Non-conforming mesh: a face belongs to more than two elements")
    return np.divmod(index[count == 1], 4)


def _quadratic(mesh, f):
    """Add mid-edge nodes and move those on the surface onto it."""
    N = len(mesh.points)
    edges, inverse = _unique_edges(mesh.tets[:, EDGES].reshape(-1, 2), N)
    edge_of = inverse.reshape(-1, 6)
    a = mesh.points[edges[:, 0]]
    d = _min_image(mesh.points[edges[:, 1]] - a)
    middle = a + 0.5 * d

    element, face = boundary_faces(mesh.tets)
    surface = np.unique(edge_of[element[:, None], FACE_EDGES[face]])
    target = _project(f, middle[surface], 0.25 * np.linalg.norm(d[surface], axis=1))
    curved = middle.copy()
    curved[surface] = target

    tets = np.column_stack([mesh.tets, N + edge_of])
    straightened = np.zeros(len(tets), bool)
    for _ in range(20):  # straighten invalid elements until all are valid
        out = Mesh(np.concatenate([mesh.points, curved]), tets, parents=mesh.parents)
        bad = _scaled_jacobian(out.element_points()) < 0.1
        new = bad & ~straightened
        if not new.any():
            break
        straightened |= bad
        ids = np.unique(edge_of[new])
        curved[ids] = middle[ids]
    out.straightened = int(straightened.sum())
    return out


def _project(f, p, limit, steps=8):
    """Newton projection of points onto f = 0, moving at most ``limit``."""
    x, eps = p.copy(), 1e-6
    for _ in range(steps):
        v = f(x)
        g = np.stack([(f(x + e) - f(x - e)) / (2 * eps) for e in eps * np.eye(3)], 1)
        x = x - (v / np.maximum((g * g).sum(1), 1e-6))[:, None] * g
    ok = (np.abs(f(x)) < 1e-8) & (np.linalg.norm(x - p, axis=1) <= limit)
    return np.where(ok[:, None], x, p)


def shape_gradients(xi, nodes):
    """Reference gradients (Q, nodes, 3) of Tet4 or Tet10 at points xi (Q, 3)."""
    dL = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    if nodes == 4:
        return np.broadcast_to(dL, (len(xi), 4, 3))
    L = np.column_stack([1 - xi.sum(1), xi])
    vertex = (4 * L - 1)[:, :, None] * dL
    i, j = EDGES.T
    return np.concatenate([vertex, 4 * (L[:, i, None] * dL[j] + L[:, j, None] * dL[i])], 1)


def _scaled_jacobian(x):
    """Smallest det J over the 10 nodes, relative to the straight element."""
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    nodes = np.concatenate([v, v[EDGES].mean(1)])
    J = np.einsum("qna,eni->eqia", shape_gradients(nodes, 10), x)
    return np.linalg.det(J).min(1) / np.linalg.det(x[:, 1:4] - x[:, :1])


def write_vtu(mesh, path):
    """Write the mesh, unwrapped, for ParaView."""
    x = mesh.element_points().reshape(-1, 3)
    _, index, inverse = np.unique(np.round(x, 9), axis=0, return_index=True, return_inverse=True)
    cells, k = inverse.reshape(mesh.tets.shape), mesh.tets.shape[1]
    text = lambda a, fmt: "\n".join(" ".join(fmt % v for v in row) for row in a)
    with open(path, "w") as fh:
        fh.write('<VTKFile type="UnstructuredGrid" version="1.0"><UnstructuredGrid>'
                 f'<Piece NumberOfPoints="{len(index)}" NumberOfCells="{len(cells)}">'
                 '<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n'
                 + text(x[index], "%.10g") + '\n</DataArray></Points><Cells>'
                 '<DataArray type="Int64" Name="connectivity" format="ascii">\n' + text(cells, "%d")
                 + '\n</DataArray><DataArray type="Int64" Name="offsets" format="ascii">\n'
                 + "\n".join(str(k * (i + 1)) for i in range(len(cells)))
                 + '\n</DataArray><DataArray type="UInt8" Name="types" format="ascii">\n'
                 + "\n".join(["10" if k == 4 else "24"] * len(cells))
                 + '\n</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>\n')
