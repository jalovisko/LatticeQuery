"""Solver-aware adaptive meshing of unit cells.

    result, mesh, history = adapt(field, n=12, tol=0.01)

Solve, estimate the error of every element, refine the background grid where
it is largest, mesh again, and repeat. The effective stiffness is the strain
energy of the cell, so its error is an energy error, with two sources:

* discretisation: the difference between the computed strain and a smoothed
  (recovered) one, after O.C. Zienkiewicz, J.Z. Zhu (1987), Int. J. Numer.
  Methods Eng. 24, 337-357;
* geometry: where the mesh surface misses the true one, as at chamfered
  joints, stiffness changes by the energy density times the missed volume.

With W(x) = trace(C^-1 eps^T D eps), taken over the six load cases, both are
relative errors of the stiffness summed over its six eigenmodes, so soft
directions count as much as stiff ones. They are estimates, not bounds.
"""

from __future__ import annotations

import numpy as np

import mesher
from fem import default_xp, free_memory, homogenize, isotropic, quadrature, strain_matrix
from mesher import EDGES, FACE_EDGES, FACES, shape_gradients

# Points on a triangle: the centres of its four equal sub-triangles.
_FACE_POINTS = np.array([[1, 1, 1], [4, 1, 1], [1, 4, 1], [1, 1, 4]]) / [[3], [6], [6], [6]]


def _shape(xi):
    """Tet10 shape functions (Q, 10)."""
    L = np.column_stack([1 - xi.sum(1), xi])
    return np.column_stack([L * (2 * L - 1), 4 * L[:, EDGES[:, 0]] * L[:, EDGES[:, 1]]])


def indicators(f, mesh, result, xp=None):
    """Discretisation and geometry error indicators of every element (Tet10)."""
    if mesh.order != 2:
        raise ValueError("The error estimate needs a quadratic mesh")
    xp = default_xp() if xp is None else xp
    D = xp.asarray(isotropic())
    Cinv = xp.asarray(np.linalg.inv(result.C))
    X, tets = xp.asarray(mesh.element_points()), xp.asarray(mesh.tets)
    M, N = len(mesh.tets), len(mesh.points)
    u = xp.asarray(result.u).reshape(N, 3, 6)[tets].reshape(M, 30, 6)

    def strain(dN):
        J = xp.einsum("na,eni->eia", dN, X)
        B = strain_matrix(dN, xp.linalg.inv(J), xp)
        return B @ u + xp.eye(6), xp.linalg.det(J)

    def energy(e):
        return xp.einsum("eai,ab,ebj,ij->e", e, D, e, Cinv, optimize=True)

    # Recovered strain: the volume-weighted average at every node.
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    at_nodes = shape_gradients(np.concatenate([v, v[EDGES].mean(1)]), 10)
    volume = xp.linalg.det(X[:, 1:4] - X[:, :1]) / 6
    weight, total = xp.zeros(N), xp.zeros((N, 36))
    W = xp.zeros((M, 10))
    for a in range(10):
        e, _ = strain(xp.asarray(at_nodes[a]))
        W[:, a] = energy(e)
        weight += xp.bincount(tets[:, a], weights=volume, minlength=N)
        flat = (36 * tets[:, a, None] + xp.arange(36)).ravel()
        total += xp.bincount(flat, weights=(e.reshape(M, 36) * volume[:, None]).ravel(),
                             minlength=36 * N).reshape(N, 36)
    recovered = (total / weight[:, None])[tets].reshape(M, 10, 6, 6)

    xi, w = quadrature(2)
    dN, shape = xp.asarray(shape_gradients(xi, 10)), xp.asarray(_shape(xi))
    discretisation = xp.zeros(M)
    for q in range(len(w)):
        e, det = strain(dN[q])
        discretisation += w[q] * det * energy(xp.einsum("n,enij->eij", shape[q], recovered) - e)

    # Distance from the mesh surface to the true one, times the energy density.
    to_numpy = lambda a: a.get() if hasattr(a, "get") else a
    element, face = mesher.boundary_faces(mesh.tets)
    local = np.column_stack([FACES, 4 + FACE_EDGES])[face]
    x = mesh.element_points()[element[:, None], local]
    L = _FACE_POINTS
    i, j = FACES[0][[0, 1, 0]], FACES[0][[1, 2, 2]]  # the edges of FACE_EDGES, in order
    N_face = np.column_stack([L * (2 * L - 1), 4 * L[:, i] * L[:, j]])
    points = np.einsum("qn,fni->fqi", N_face, x)
    gap = np.abs(f(points.reshape(-1, 3))).reshape(-1, len(L)).mean(1)
    area = 0.5 * np.linalg.norm(np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), axis=1)
    density = to_numpy(W)[element[:, None], local].mean(1)
    geometry = np.bincount(element, weights=gap * area * density, minlength=M)
    return to_numpy(discretisation), geometry


def adapt(f, n=12, tol=0.01, max_dofs=1_500_000, max_steps=25, fraction=0.5, verbose=False, xp=None):
    """Refine until the estimated relative stiffness error is below ``tol``.

    ``n`` sets the first, uniform grid: two cubes per sheet thickness or strut
    diameter. Every step refines the elements that hold ``fraction`` of the
    estimated error. Returns the last result, its mesh and one record per step.
    """
    grid = mesher.background(n)
    history = []
    for step in range(max_steps):
        mesh = mesher.mesh_cell(f, grid)
        result = homogenize(mesh, xp=xp)
        discretisation, geometry = indicators(f, mesh, result, xp)
        history.append(dict(step=step, elements=len(mesh.tets), dofs=result.dofs, density=result.volume_fraction,
                            discretisation=discretisation.sum(), geometry=geometry.sum(),
                            E100=result.young_modulus(), E001=result.young_modulus((0, 0, 1)),
                            E111=result.young_modulus((1, 1, 1)), min_dihedral=mesh.min_dihedral()[0],
                            straightened=mesh.straightened, iterations=result.iterations, seconds=result.seconds))
        free_memory()
        if verbose:
            print("  ".join(f"{k} {v:.5g}" for k, v in history[-1].items()), flush=True)
        error = np.bincount(mesh.parents, weights=discretisation + geometry, minlength=len(grid.tets))
        if error.sum() < tol or result.dofs > max_dofs:
            break
        order = np.argsort(-error)
        count = np.searchsorted(np.cumsum(error[order]), fraction * error.sum()) + 1
        grid = grid.refine(order[:count])
    return result, mesh, history
