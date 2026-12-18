"""Finite-element homogenization on a periodic tetrahedral mesh.

Voids are truly empty. The periodic displacement fluctuation is solved for six
unit macroscopic strains with Jacobi-preconditioned conjugate gradients,
applying the element matrices directly (no global matrix), on the GPU with
CuPy or on the CPU with NumPy.
"""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np
from scipy.special import roots_jacobi

from mesher import shape_gradients

try:
    import cupy as cp
except ImportError:
    cp = None


def default_xp():
    if cp is not None:
        try:
            cp.cuda.runtime.getDeviceCount()
            return cp
        except Exception:
            pass
    return np


def free_memory():
    """Return cached GPU memory to the system."""
    if default_xp() is cp and cp is not None:
        cp.get_default_memory_pool().free_all_blocks()


def quadrature(m):
    """Conical Gauss rule on the unit tetrahedron, exact to degree 2m - 1."""
    rules = []
    for k in (0, 1, 2):
        x, w = roots_jacobi(m, k, 0)
        rules.append(((x + 1) / 2, w / 2 ** (k + 1)))
    (z, wz), (y, wy), (x, wx) = rules
    X, Y, Z = np.meshgrid(x, y, z, indexing="ij")
    points = np.stack([X, Y * (1 - X), Z * (1 - X) * (1 - Y)], -1).reshape(-1, 3)
    return points, np.einsum("i,j,k->ijk", wx, wy, wz).ravel()


def isotropic(E=1.0, nu=0.3):
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    D = np.diag([2 * mu] * 3 + [mu] * 3)
    D[:3, :3] += lam
    return D


def strain_matrix(dN, J_inverse, xp):
    """Strain-displacement matrices (M, 6, 3 k) at one reference point."""
    G = xp.einsum("na,eai->eni", dN, J_inverse)
    M, k = G.shape[:2]
    B = xp.zeros((M, 6, k, 3))
    for i in range(3):
        B[:, i, :, i] = G[:, :, i]
    for row, (i, j) in zip((3, 4, 5), ((1, 2), (0, 2), (0, 1))):
        B[:, row, :, i] = G[:, :, j]
        B[:, row, :, j] = G[:, :, i]
    return B.reshape(M, 6, 3 * k)


@dataclass
class Result:
    C: np.ndarray            # (6, 6) effective stiffness, Voigt 11 22 33 23 13 12
    iterations: int
    seconds: float
    volume_fraction: float
    dofs: int
    u: object = None         # (3 N, 6) displacement fluctuations, on the solver's device

    def young_modulus(self, direction=(1, 0, 0)):
        x, y, z = np.asarray(direction, float) / np.linalg.norm(direction)
        v = np.array([x * x, y * y, z * z, y * z, x * z, x * y])
        return 1 / (v @ np.linalg.inv(self.C) @ v)


def homogenize(mesh, E_solid=1.0, nu_solid=0.3, tol=1e-6, max_iter=20000, xp=None):
    xp = default_xp() if xp is None else xp
    start = time.perf_counter()
    D = xp.asarray(isotropic(E_solid, nu_solid))
    k = mesh.tets.shape[1]
    xi, w = quadrature(1 if k == 4 else 3)
    dN = xp.asarray(shape_gradients(xi, k))
    X = xp.asarray(mesh.element_points())
    tets = xp.asarray(mesh.tets)
    M, N = len(mesh.tets), len(mesh.points)

    Ke = xp.zeros((M, 3 * k, 3 * k))
    Fe = xp.zeros((M, 3 * k, 6))
    volume = 0.0
    for q in range(len(w)):
        J = xp.einsum("na,eni->eia", dN[q], X)
        det = xp.linalg.det(J)
        if float(det.min()) <= 0:
            raise ValueError("The mesh has inverted elements")
        B = strain_matrix(dN[q], xp.linalg.inv(J), xp)
        DB = (D @ B) * (w[q] * det)[:, None, None]
        Ke += B.transpose(0, 2, 1) @ DB
        Fe += DB.transpose(0, 2, 1)
        volume += float(w[q] * det.sum())

    dof = (3 * tets[:, :, None] + xp.arange(3)).reshape(M, 3 * k)
    flat = (6 * dof[:, :, None] + xp.arange(6)).ravel()

    def scatter(y):
        return xp.bincount(flat, weights=y.ravel(), minlength=18 * N).reshape(3 * N, 6)

    diagonal = xp.bincount(dof.ravel(), weights=xp.einsum("eii->ei", Ke).ravel(), minlength=3 * N)[:, None]
    F = scatter(Fe)

    u = xp.zeros_like(F)
    r = -F
    z = r / diagonal
    p = z
    rz = (r * z).sum(0)
    # Load cases that need (almost) no fluctuation stop at round-off level.
    scale = xp.bincount(dof.ravel(), weights=xp.abs(Fe).max(2).ravel(), minlength=3 * N)[:, None]
    floor = 1e-26 * (scale ** 2 / diagonal).sum()
    target = xp.maximum(tol ** 2 * rz, floor)
    active = rz > target
    n = 0
    while n < max_iter and bool(active.any()):
        for _ in range(25):  # converged cases are frozen on the device
            Ap = scatter(Ke @ p[dof])
            pAp = (p * Ap).sum(0)
            ok = active & (pAp > 0)
            step = xp.where(ok, rz / xp.where(ok, pAp, 1), 0)
            u += step * p
            r = r - step * Ap
            z = r / diagonal
            rz_new = xp.where(ok, (r * z).sum(0), rz)
            p = z + xp.where(ok, rz_new / xp.where(ok, rz, 1), 0) * p
            rz = rz_new
            active = ok & (rz > target)
            n += 1
    if not bool(xp.isfinite(rz).all()) or bool((rz > target).any()):
        raise RuntimeError(f"No convergence in {n} iterations")

    C = volume * D + F.T @ u
    C = 0.5 * (C + C.T)
    C = C.get() if hasattr(C, "get") else C
    return Result(C, n, time.perf_counter() - start, volume, 3 * N, u)
