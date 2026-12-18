"""Convergence study: linear against quadratic tetrahedra, uniform against
adaptive, sharp against blended joints.

    python validate.py            # everything, a few minutes on the GPU
    python validate.py --report   # only the table and plot, from the saved data

Writes results/convergence.csv, .md and .png.
"""

import csv
import sys
from pathlib import Path

import numpy as np

import fields
from adapt import adapt
from fem import free_memory, homogenize
from mesher import mesh_cell, write_vtu

OUT = Path(__file__).resolve().parent / "results"
CASES = {  # field, E along
    "rod, r = 0.2": (fields.rod(0.2), (0, 0, 1)),
    "gyroid, t = 0.1": (fields.gyroid(0.1), (1, 0, 0)),
    "bcc, sharp joints": (fields.lattice("bcc", 0.08, 0.1), (1, 0, 0)),
    "bcc, blend 0.02": (fields.lattice("bcc", 0.08, 0.1, blend=0.02), (1, 0, 0)),
}
SIZES = (12, 14, 16, 20, 24, 30, 36, 40)


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for case, (f, direction) in CASES.items():
        for order in (1, 2):
            for n in SIZES:
                mesh = mesh_cell(f, n, order)
                r = homogenize(mesh)
                free_memory()
                lo, hi = mesh.min_dihedral()
                rows.append(dict(case=case, order=order, n=n, elements=len(mesh.tets), dofs=r.dofs,
                                 density=r.volume_fraction, E=r.young_modulus(direction), min_dihedral=lo,
                                 max_dihedral=hi, straightened=mesh.straightened, iterations=r.iterations,
                                 solve_seconds=r.seconds))
                print(*(f"{v:.5g}" if isinstance(v, float) else v for v in rows[-1].values()), flush=True)
        if not case.startswith("rod"):
            for h in adapt(f, 14, tol=0.004, max_dofs=600_000)[2]:
                rows.append(dict(case=case, order="adaptive", n=14, elements=h["elements"], dofs=h["dofs"],
                                 density=h["density"], E=h["E100"], min_dihedral=h["min_dihedral"],
                                 straightened=h["straightened"], iterations=h["iterations"],
                                 solve_seconds=h["seconds"], estimate=h["discretisation"] + h["geometry"]))
                print(*(f"{v:.5g}" if isinstance(v, float) else v for v in rows[-1].values()), flush=True)
    with open(OUT / "convergence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[*rows[0], "estimate"])
        w.writeheader()
        w.writerows(rows)

    write_vtu(mesh_cell(CASES["gyroid, t = 0.1"][0], 16), OUT / "gyroid.vtu")
    report()


def report():
    """Table and plot from results/convergence.csv."""
    with open(OUT / "convergence.csv") as fh:
        rows = [{k: v if k == "case" or v in ("", "adaptive") else float(v) for k, v in r.items()}
                for r in csv.DictReader(fh)]

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(CASES), figsize=(4 * len(CASES), 3.8))
    lines = ["# Mesh convergence\n", "E is along z for the rod and [100] otherwise. The rod's reference is exact; "
             "the others use the quadratic mesh with the most unknowns, so its error is 0 by definition. The estimate is the "
             "adaptive method's own, summed over the six eigenmodes of the stiffness.\n",
             "| case | elements | n | unknowns | density | E | error | smallest dihedral | estimate | solve (s) |",
             "|" + "---|" * 10]
    for ax, case in zip(axes, CASES):
        ref = np.pi * 0.04 if case.startswith("rod") else max(
            (r for r in rows if r["case"] == case and r["order"] != 1), key=lambda r: r["dofs"])["E"]
        for order, label, colour in ((1, "linear (Tet4)", "#c2571a"), (2, "quadratic (Tet10)", "#1f5fa8"),
                                     ("adaptive", "adaptive Tet10", "#2a8a57")):
            d = [r for r in rows if r["case"] == case and r["order"] == order]
            if not d:
                continue
            error = np.array([abs(r["E"] / ref - 1) for r in d])
            show = error > 0
            ax.loglog(np.array([r["dofs"] for r in d])[show], error[show], "o-", ms=4, color=colour, label=label)
            for r in d:
                lines.append(f"| {case} | {label} | {r['n']:.0f} | {r['dofs']:.0f} | {r['density']:.5f} | {r['E']:.6f} | "
                             f"{r['E'] / ref - 1:+.2%} | {r['min_dihedral']:.0f} | "
                             + (f"{r['estimate']:.3f}" if r["estimate"] != "" else "") + " | "
                             f"{r['solve_seconds']:.1f} |")
        ax.set_title(case)
        ax.set_xlabel("unknowns")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel("relative error in E")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(OUT / "convergence.png", dpi=140)
    (OUT / "convergence.md").write_text("\n".join(lines) + "\n\n![Convergence](convergence.png)\n")


if __name__ == "__main__":
    report() if "--report" in sys.argv else main()
