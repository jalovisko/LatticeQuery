"""FFT-based homogenization of periodic linear elastic microstructures.

Computes the effective (homogenized) stiffness of a periodic unit cell given
on a voxel grid, by solving the cell problem with the Fourier-Galerkin method
and conjugate gradients:

    J. Zeman, J. Vondrejc, J. Novak, I. Marek (2010), "Accelerating a FFT-based
    solver for numerical homogenization of periodic media by conjugate
    gradients", J. Comput. Phys. 229, 8065-8071.
    T.W.J. de Geus et al. (2017), "Finite strain FFT-based non-linear solvers
    made simple", Comput. Methods Appl. Mech. Eng. 318, 412-430.

For each prescribed macroscopic strain E, the strain field is E + e(x), where
the periodic fluctuation e is compatible (the symmetric gradient of a
periodic displacement). Projecting the equilibrium equation onto compatible
fields (the small-strain projection, i.e. the Green operator of an isotropic
reference medium with mu = 1/2, lambda = 0) gives a symmetric positive
semi-definite system

    G[ C(x) : e ] = -G[ C(x) : E ],

solved with CG. G is applied in Fourier space, so each iteration costs one
forward and one inverse FFT of the six stress components: on the GPU these
run on cuFFT through CuPy.

Phases are isotropic (Lame parameters per voxel). Voids are a very compliant
phase (stiffness ratio `void_stiffness`), the standard way to keep the
problem well-posed.

Everything works with NumPy too: pass ``xp=numpy`` (the default without CuPy).
"""

from __future__ import annotations

import time
from dataclasses import dataclass

import numpy as np

try:
    import cupy as cp
except ImportError:  # CPU only
    cp = None

# Voigt order with engineering shear strains: 11, 22, 33, 23, 13, 12.
VOIGT = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def default_xp():
    if cp is not None:
        try:
            cp.cuda.runtime.getDeviceCount()
            return cp
        except Exception:
            pass
    return np


def lame(E, nu):
    return E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))


@dataclass
class Result:
    C: np.ndarray            # (6, 6) effective stiffness, Voigt notation
    iterations: list         # CG iterations per load case
    seconds: float
    volume_fraction: float

    def cubic(self):
        """C11, C12, C44 averaged over the cubic-symmetric entries."""
        C = self.C
        return (np.mean(np.diag(C)[:3]),
                np.mean([C[0, 1], C[0, 2], C[1, 2]]),
                np.mean(np.diag(C)[3:]))

    def young_modulus(self, direction=(1, 0, 0)):
        """Effective Young's modulus along ``direction``."""
        n = np.asarray(direction, float)
        n /= np.linalg.norm(n)
        # Unit uniaxial stress along n, in Voigt (stress) components.
        s = np.array([n[0] ** 2, n[1] ** 2, n[2] ** 2, n[1] * n[2], n[0] * n[2], n[0] * n[1]])
        strain = np.linalg.solve(self.C, s)
        # Normal strain along n from Voigt strains (engineering shears).
        e_nn = (strain[0] * n[0] ** 2 + strain[1] * n[1] ** 2 + strain[2] * n[2] ** 2
                + strain[3] * n[1] * n[2] + strain[4] * n[0] * n[2] + strain[5] * n[0] * n[1])
        return 1.0 / e_nn

    def zener_ratio(self):
        """2 C44 / (C11 - C12): 1 for an isotropic material."""
        c11, c12, c44 = self.cubic()
        return 2 * c44 / (c11 - c12)


def homogenize(
    fraction,
    E_solid: float = 1.0,
    nu_solid: float = 0.3,
    void_stiffness: float = 1e-3,
    tol: float = 1e-6,
    max_iter: int = 5000,
    xp=None,
) -> Result:
    """Effective stiffness of a periodic cell.

    Args:
        fraction: (N1, N2, N3) solid volume fraction of each voxel, in [0, 1].
            Partial voxels mix the phase stiffnesses linearly. Prefer odd
            sizes: on even ones the Nyquist mode is dropped, which costs
            accuracy at sharp interfaces (0.5% on a laminate at 64^3).
        E_solid, nu_solid: isotropic solid material.
        void_stiffness: Young's modulus of the void phase relative to the solid.
        tol: relative CG residual at which to stop.
        xp: cupy (GPU) or numpy (CPU). Default: cupy if a GPU is available.

    Computation is in float64: at realistic stiffness contrasts, float32
    round-off stalls or derails CG.
    """
    xp = xp or default_xp()
    t0 = time.perf_counter()
    axes = (-3, -2, -1)

    phi = xp.asarray(fraction, dtype=xp.float64)
    shape = phi.shape
    lam_s, mu_s = lame(E_solid, nu_solid)
    lam_v, mu_v = lame(E_solid * void_stiffness, nu_solid)
    lam = lam_v + (lam_s - lam_v) * phi
    mu = mu_v + (mu_s - mu_v) * phi

    # Wave vectors of the real FFT; the Nyquist mode of an even axis has no
    # well-defined gradient and is dropped.
    def freqs(n, real=False):
        k = np.fft.rfftfreq(n) * n if real else np.fft.fftfreq(n) * n
        if n % 2 == 0:
            k[np.abs(k) == n // 2] = 0
        return k
    q = np.meshgrid(freqs(shape[0]), freqs(shape[1]), freqs(shape[2], real=True), indexing="ij")
    q = [xp.asarray(a) for a in q]
    q2 = q[0] ** 2 + q[1] ** 2 + q[2] ** 2
    # Zero for the mean and the dropped Nyquist modes: they are projected out.
    inv_q2 = xp.where(q2 > 0, 1 / xp.where(q2 > 0, q2, 1), 0)

    # Symmetric tensor fields are stored as (load case, component, x, y, z)
    # with the six components 11, 22, 33, 23, 13, 12 (tensor, not engineering).
    comp = {(0, 0): 0, (1, 1): 1, (2, 2): 2, (1, 2): 3, (2, 1): 3, (0, 2): 4, (2, 0): 4, (0, 1): 5, (1, 0): 5}
    weight = xp.asarray([1.0, 1.0, 1.0, 2.0, 2.0, 2.0]).reshape(1, 6, 1, 1, 1)

    def stress(e):
        """sigma = lam tr(e) I + 2 mu e."""
        s = 2 * mu * e
        s[:, :3] += (lam * (e[:, 0] + e[:, 1] + e[:, 2]))[:, None]
        return s

    def project(s):
        """Orthogonal projection onto compatible strains (symmetric gradients):
        (a q + q a) / |q|^2 - q q (q . a) / |q|^4, with a = s q, and zero mean."""
        S = xp.fft.rfftn(s, axes=axes)
        a = [sum(S[:, comp[i, j]] * q[j] for j in range(3)) for i in range(3)]
        qa = (a[0] * q[0] + a[1] * q[1] + a[2] * q[2]) * inv_q2
        G = xp.empty_like(S)
        for (i, j), c in comp.items():
            if i <= j:
                G[:, c] = (a[i] * q[j] + a[j] * q[i] - q[i] * q[j] * qa) * inv_q2
        return xp.fft.irfftn(G, s=shape, axes=axes)

    def dot(a, b):
        """Tensor inner product per load case."""
        return (weight * a * b).sum(axis=(1, 2, 3, 4))

    # Six unit macroscopic strains (engineering shear strain of 1 = tensor 0.5).
    E_macro = xp.zeros((6, 6, 1, 1, 1))
    for col in range(6):
        E_macro[col, col] = 1.0 if col < 3 else 0.5
    E_macro = E_macro * xp.ones(shape)

    # Batched CG on G[C:e] = -G[C:E], one system per load case.
    e = xp.zeros_like(E_macro)
    s0 = stress(E_macro)
    r = -project(s0)
    p = r.copy()
    rr = dot(r, r)
    rr0 = rr.copy()
    if not bool(xp.isfinite(rr0).all()):
        raise FloatingPointError("Non-finite right-hand side")
    # Relative tolerance, with a floor at round-off level for cases that need
    # (almost) no fluctuation, such as in-plane shear of a laminate.
    target = xp.maximum(tol ** 2 * rr0, 1e-28 * dot(s0, s0))
    active = rr > target          # per load case, kept on the device
    iterations = xp.zeros(6, dtype=xp.int64)
    n = 0
    while n < max_iter:
        Ap = project(stress(p))
        pAp = dot(p, Ap)
        # A converged case is frozen at once: continuing would divide
        # round-off by round-off and wreck the solution.
        ok = active & (pAp > 0)
        alpha = xp.where(ok, rr / xp.where(ok, pAp, 1), 0)
        e += alpha.reshape(6, 1, 1, 1, 1) * p
        r -= alpha.reshape(6, 1, 1, 1, 1) * Ap
        rr_new = xp.where(ok, dot(r, r), rr)
        beta = xp.where(ok, rr_new / xp.where(ok, rr, 1), 0)
        p = r + beta.reshape(6, 1, 1, 1, 1) * p
        rr = rr_new
        iterations += ok
        active = ok & (rr > target)
        n += 1
        if n % 10 == 0:  # checking on the host synchronises with the GPU
            if not bool(xp.isfinite(rr).all()):
                raise FloatingPointError("The solver diverged (non-finite residual)")
            if not bool(active.any()):
                break
    else:
        worst = float(xp.sqrt((rr / rr0).max()))
        raise RuntimeError(f"No convergence after {max_iter} iterations (relative residual {worst:.1e})")
    iterations = (xp.asnumpy(iterations) if xp is cp else iterations).tolist()

    s = stress(E_macro + e).mean(axis=(2, 3, 4))
    C = xp.asnumpy(s).T if xp is cp else s.T
    return Result(0.5 * (C + C.T), iterations, time.perf_counter() - t0, float(phi.mean()))
