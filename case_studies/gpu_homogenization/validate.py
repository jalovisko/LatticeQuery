"""Validate the GPU homogenization solver and run a first density sweep.

    python validate.py [--quick]

Writes results/validation.md, results/density_sweep.csv and
results/density_sweep.png. --quick uses coarser grids (for a smoke test).
"""

import argparse
import csv
import time
from pathlib import Path

import numpy as np

import microstructures as ms
from homogenize import default_xp, homogenize, lame

OUT = Path(__file__).parent / "results"


def bulk_shear(C):
    """Voigt-Reuss-Hill bulk and shear moduli of a stiffness matrix."""
    S = np.linalg.inv(C)
    Kv = (C[0, 0] + C[1, 1] + C[2, 2] + 2 * (C[0, 1] + C[1, 2] + C[0, 2])) / 9
    Gv = (C[0, 0] + C[1, 1] + C[2, 2] - C[0, 1] - C[1, 2] - C[0, 2] + 3 * (C[3, 3] + C[4, 4] + C[5, 5])) / 15
    Kr = 1 / (S[0, 0] + S[1, 1] + S[2, 2] + 2 * (S[0, 1] + S[1, 2] + S[0, 2]))
    Gr = 15 / (4 * (S[0, 0] + S[1, 1] + S[2, 2]) - 4 * (S[0, 1] + S[1, 2] + S[0, 2]) + 3 * (S[3, 3] + S[4, 4] + S[5, 5]))
    return 0.5 * (Kv + Kr), 0.5 * (Gv + Gr)


def hashin_shtrikman_upper(f, E=1.0, nu=0.3):
    """Upper bounds on bulk and shear modulus of a porous solid (solid fraction f)."""
    lam, mu = lame(E, nu)
    K = lam + 2 * mu / 3
    return 4 * mu * K * f / (4 * mu + 3 * K * (1 - f)), mu * f * (9 * K + 8 * mu) / (9 * K + 8 * mu + 6 * (1 - f) * (K + 2 * mu))


def backus(f, void=1e-3, nu=0.3):
    """Exact stiffness of a laminate (layers normal to z, solid fraction f)."""
    w = np.array([f, 1 - f])
    lam, mu = np.array([lame(1.0, nu), lame(void, nu)]).T
    av = lambda x: (w * x).sum()
    P = lam + 2 * mu
    C33 = 1 / av(1 / P)
    C13 = C33 * av(lam / P)
    C11 = av(4 * mu * (lam + mu) / P) + C33 * av(lam / P) ** 2
    C66 = av(mu)
    C = np.zeros((6, 6))
    C[0, 0] = C[1, 1] = C11
    C[0, 1] = C[1, 0] = C11 - 2 * C66
    C[0, 2] = C[2, 0] = C[1, 2] = C[2, 1] = C13
    C[2, 2] = C33
    C[3, 3] = C[4, 4] = 1 / av(1 / mu)
    C[5, 5] = C66
    return C


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    # Odd grids: an even grid has a Nyquist mode that cannot be made
    # compatible, which costs accuracy at sharp interfaces.
    n = 33 if args.quick else 65
    OUT.mkdir(exist_ok=True)
    xp = default_xp()
    report = [f"# Validation of the FFT homogenization solver\n\nDevice: {'GPU (CuPy/cuFFT)' if xp.__name__ == 'cupy' else 'CPU (NumPy)'}. "
              f"Solid: E = 1, nu = 0.3. Voids: 1e-3 x solid stiffness unless noted. Grid: {n}^3 unless noted.\n"]

    # 1. Laminate: exact solution (Backus averaging).
    rows = []
    for f in (0.25, 0.5):
        phi = ms.laminate(n, f)
        r = homogenize(phi, xp=xp)
        exact = backus(phi.mean())  # the layer is a whole number of voxels
        rows.append([f"{phi.mean():.4f}", f"{np.abs(r.C - exact).max() / np.abs(exact).max():.1e}", r.iterations[0]])
    report += ["## 1. Laminate against the exact solution\n",
               "Layered solid/void cell; the exact effective stiffness follows from Backus averaging.\n",
               table(["solid fraction", "max error / max entry", "CG iterations"], rows), ""]

    # 2. Thin simple cubic struts: E_x -> E_s * strut area for thin struts.
    rows = []
    for radius in (0.1, 0.15):
        for void in (1e-3, 1e-4):
            r = homogenize(ms.simple_cubic(n, radius), void_stiffness=void, xp=xp)
            theory = np.pi * radius ** 2
            rows.append([radius, void, f"{r.young_modulus():.5f}", f"{theory:.5f}", f"{100 * (r.young_modulus() / theory - 1):+.1f}%", max(r.iterations)])
    report += ["## 2. Simple cubic struts against slender-beam theory\n",
               "For thin straight struts, axial stiffness is carried by the struts along the load: E_x ~ E_s * pi r^2 (cell size 1). "
               "The excess comes from the nodes, the stiff voids and voxelisation.\n",
               table(["strut radius", "void stiffness", "E_x (FFT)", "E_s pi r^2", "difference", "CG iterations"], rows), ""]

    # 3. Gyroid: bounds, symmetry and convergence.
    rows = []
    reference = None
    for m in ((33, 49, 65) if args.quick else (33, 49, 65, 97, 129)):
        r = homogenize(ms.gyroid_sheet(m, 0.1), xp=xp)
        reference = r
        rows.append([f"{m}^3", f"{r.volume_fraction:.4f}", *(f"{c:.5f}" for c in r.cubic()), f"{r.young_modulus():.5f}", f"{r.seconds:.1f}"])
    report += ["## 3. Gyroid sheet (thickness 0.1 cell): grid convergence\n",
               table(["grid", "solid fraction", "C11", "C12", "C44", "E", "seconds"], rows), ""]

    r = reference
    K, G = bulk_shear(r.C)
    Kb, Gb = hashin_shtrikman_upper(r.volume_fraction)
    off = np.abs(r.C - np.diag(np.diag(r.C)))
    off[:3, :3] = 0
    report += ["Finest grid:\n",
               f"* Bulk modulus {K:.5f} <= Hashin-Shtrikman upper bound {Kb:.5f}: {'yes' if K <= Kb else 'NO'}",
               f"* Shear modulus {G:.5f} <= Hashin-Shtrikman upper bound {Gb:.5f}: {'yes' if G <= Gb else 'NO'}",
               f"* Cubic symmetry: C11/C22/C33 spread {np.ptp(np.diag(r.C)[:3]) / r.C[0, 0]:.1e}, largest non-cubic entry {off.max() / r.C[0, 0]:.1e} of C11",
               f"* Zener anisotropy ratio 2 C44 / (C11 - C12) = {r.zener_ratio():.3f} (1 = isotropic)",
               f"* E along [100] {r.young_modulus((1, 0, 0)):.5f}, along [111] {r.young_modulus((1, 1, 1)):.5f}", ""]

    rows = []
    for void in (1e-2, 1e-3, 1e-4):
        r = homogenize(ms.gyroid_sheet(n, 0.1), void_stiffness=void, xp=xp)
        rows.append([void, f"{r.young_modulus():.5f}", max(r.iterations), f"{r.seconds:.1f}"])
    report += ["## 4. Sensitivity to the void stiffness (gyroid)\n",
               table(["void stiffness", "E", "CG iterations", "seconds"], rows), ""]

    # 5. GPU against CPU.
    if xp.__name__ == "cupy":
        phi = ms.gyroid_sheet(33, 0.1)
        g = homogenize(phi, xp=xp)
        c = homogenize(phi, xp=np)
        report += ["## 5. GPU against CPU (gyroid, 33^3)\n",
                   f"Largest difference {np.abs(g.C - c.C).max():.1e}; GPU {g.seconds:.2f} s, CPU {c.seconds:.2f} s ({c.seconds / g.seconds:.0f}x).", ""]

    # 6. Density sweep: the start of a dataset for a surrogate model.
    sweep = []
    for name, cell in (("gyroid", ms.gyroid_sheet), ("schwartz_p", ms.schwartz_p_sheet)):
        for t in np.linspace(0.03, 0.2, 5 if args.quick else 9):
            r = homogenize(cell(n, t), xp=xp)
            K, G = bulk_shear(r.C)
            sweep.append(dict(surface=name, thickness=round(t, 4), density=r.volume_fraction,
                              C11=r.cubic()[0], C12=r.cubic()[1], C44=r.cubic()[2],
                              E100=r.young_modulus((1, 0, 0)), E111=r.young_modulus((1, 1, 1)),
                              zener=r.zener_ratio(), K=K, G=G, seconds=r.seconds))
    with open(OUT / "density_sweep.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(sweep[0]))
        w.writeheader()
        w.writerows(sweep)

    rows = []
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6, 4.2))
    for name, colour in (("gyroid", "#1f6fb4"), ("schwartz_p", "#d1641b")):
        d = [s for s in sweep if s["surface"] == name]
        rho = np.array([s["density"] for s in d])
        for key, style in (("E100", "-o"), ("E111", "--s")):
            E = np.array([s[key] for s in d])
            n_exp, logc = np.polyfit(np.log(rho), np.log(E), 1)
            rows.append([name, key, f"{np.exp(logc):.3f}", f"{n_exp:.2f}"])
            ax.loglog(rho, E, style, color=colour, ms=4, label=f"{name} {key[1:]}: n = {n_exp:.2f}")
    ax.set_xlabel("relative density")
    ax.set_ylabel("E / E_s")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    ax.set_title("Sheet TPMS stiffness (FFT homogenization)")
    fig.tight_layout()
    fig.savefig(OUT / "density_sweep.png", dpi=150)

    total = sum(s["seconds"] for s in sweep)
    report += ["## 6. Density sweep (sheet thickness 0.03 to 0.2 of the cell)\n",
               f"{len(sweep)} cells in {total:.0f} s ({total / len(sweep):.1f} s each). Data: `density_sweep.csv`, plot: `density_sweep.png`.\n",
               "Power-law fit E / E_s = C rho^n (Gibson-Ashby form):\n",
               table(["surface", "direction", "C", "n"], rows), ""]

    (OUT / "validation.md").write_text("\n".join(report) + "\n")
    print("\n".join(report))


if __name__ == "__main__":
    t = time.perf_counter()
    main()
    print(f"total {time.perf_counter() - t:.0f} s")
