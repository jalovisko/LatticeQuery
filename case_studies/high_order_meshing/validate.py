"""Convergence study: linear against quadratic tetrahedra, sharp against blended joints.

    python validate.py

Writes results/convergence.csv, .md and .png.
"""

import csv
from pathlib import Path

import numpy as np

import fields
from fem import cp, homogenize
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
                if cp is not None:
                    cp.get_default_memory_pool().free_all_blocks()
                lo, hi = mesh.min_dihedral()
                rows.append(dict(case=case, order=order, n=n, elements=len(mesh.tets), dofs=r.dofs,
                                 density=r.volume_fraction, E=r.young_modulus(direction), min_dihedral=lo,
                                 max_dihedral=hi, straightened=mesh.straightened, iterations=r.iterations,
                                 solve_seconds=r.seconds))
                print(*(f"{v:.5g}" if isinstance(v, float) else v for v in rows[-1].values()), flush=True)
    with open(OUT / "convergence.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, len(CASES), figsize=(4 * len(CASES), 3.8))
    lines = ["# Mesh convergence\n", "E is along z for the rod and [100] otherwise. The rod's reference is exact; "
             "the others use the finest quadratic mesh, so their last quadratic entry is 0 by definition.\n",
             "| case | elements | n | unknowns | density | E | error | dihedral angles | solve (s) |", "|" + "---|" * 9]
    for ax, case in zip(axes, CASES):
        ref = np.pi * 0.04 if case.startswith("rod") else [r for r in rows if r["case"] == case][-1]["E"]
        for order, label, colour in ((1, "linear (Tet4)", "#c2571a"), (2, "quadratic (Tet10)", "#1f5fa8")):
            d = [r for r in rows if r["case"] == case and r["order"] == order]
            error = np.array([abs(r["E"] / ref - 1) for r in d])
            show = error > 0
            ax.loglog(np.array([r["dofs"] for r in d])[show], error[show], "o-", ms=4, color=colour, label=label)
            for r in d:
                lines.append(f"| {case} | {label} | {r['n']} | {r['dofs']} | {r['density']:.5f} | {r['E']:.6f} | "
                             f"{r['E'] / ref - 1:+.2%} | {r['min_dihedral']:.0f}-{r['max_dihedral']:.0f} | "
                             f"{r['solve_seconds']:.1f} |")
        ax.set_title(case)
        ax.set_xlabel("unknowns")
        ax.grid(True, which="both", alpha=0.25)
    axes[0].set_ylabel("relative error in E")
    axes[0].legend()
    fig.tight_layout()
    fig.savefig(OUT / "convergence.png", dpi=140)
    (OUT / "convergence.md").write_text("\n".join(lines) + "\n\n![Convergence](convergence.png)\n")
    write_vtu(mesh_cell(CASES["gyroid, t = 0.1"][0], 16), OUT / "gyroid.vtu")


if __name__ == "__main__":
    main()
