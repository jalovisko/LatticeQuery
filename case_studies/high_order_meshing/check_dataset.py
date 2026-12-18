"""Check rows of the FFT homogenization dataset against Tet10 finite elements.

    python check_dataset.py [--per-topology 3]

Takes thin, medium and thick cells of every topology from
../gpu_homogenization/results/dataset.csv, recomputes them with empty voids on
two body-fitted meshes, and writes results/dataset_check.csv and .md. The
change between the two meshes indicates the error of the finite elements.
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

import fields
from fem import cp, homogenize
from mesher import mesh_cell

HERE = Path(__file__).resolve().parent
FFT = HERE.parent / "gpu_homogenization"
sys.path.insert(0, str(FFT))
from dataset import BEAMS  # noqa: E402  (the cells the dataset was made from)

SHEETS = {"gyroid": fields.gyroid, "schwartz_p": fields.schwartz_p, "schwartz_d": fields.schwartz_d}
KEYS = ("E100", "E001", "E111")


def field(row):
    if row["family"] == "sheet":
        t = float(row["thickness"])
        return SHEETS[row["topology"]](t), t
    r = float(row["strut_radius"])
    struts, nodes = BEAMS[row["topology"]](float(row["truncation"] or 0))
    return fields.beams(struts, r, nodes, r * float(row["node_ratio"])), 2 * r


def solve(f, n):
    r = homogenize(mesh_cell(f, n))
    if cp is not None:
        cp.get_default_memory_pool().free_all_blocks()
    return r, {"E100": r.young_modulus(), "E001": r.young_modulus((0, 0, 1)), "E111": r.young_modulus((1, 1, 1))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-topology", type=int, default=3)
    args = ap.parse_args()
    groups = defaultdict(list)
    with open(FFT / "results" / "dataset.csv") as fh:
        for row in csv.DictReader(fh):
            groups[row["topology"]].append(row)

    out = []
    for name, rows in groups.items():
        rows.sort(key=lambda r: float(r["thickness"] or r["strut_radius"]))
        for q in np.linspace(0.05, 0.95, args.per_topology):
            row = rows[int(q * len(rows))]
            f, size = field(row)
            n = int(np.clip(np.ceil(2 / size), 20, 44))
            _, coarse = solve(f, n)
            r, fine = solve(f, round(1.3 * n))
            rec = dict(id=row["id"], size=size, density_fft=float(row["density"]), density_fe=r.volume_fraction,
                       n=round(1.3 * n), dofs=r.dofs)
            for k in KEYS:
                rec |= {f"{k}_fft": float(row[k]), f"{k}_fe": fine[k], f"{k}_mesh_change": fine[k] / coarse[k] - 1}
            out.append(rec)
            print(f"{row['id']:15s} size {size:.3f} rho {rec['density_fft']:.4f}/{r.volume_fraction:.4f}  "
                  + "  ".join(f"{k} FFT {rec[k + '_fft'] / fine[k] - 1:+.1%} (mesh {rec[k + '_mesh_change']:+.1%})"
                              for k in KEYS), flush=True)

    with open(HERE / "results" / "dataset_check.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    lines = ["# FFT dataset against Tet10 finite elements\n",
             "FFT: 49^3 voxels, void stiffness 1e-4. FE: empty voids, finer of two meshes. Each entry is "
             "FFT / FE - 1, with the change between the two FE meshes in brackets. Size is the sheet "
             "thickness or strut diameter (cell = 1).\n",
             "| cell | size | density FFT / FE | " + " | ".join(KEYS) + " |", "|---|---|---|" + "---|" * len(KEYS)]
    for r in out:
        lines.append(f"| {r['id']} | {r['size']:.3f} | {r['density_fft']:.4f} / {r['density_fe']:.4f} | " + " | ".join(
            f"{r[k + '_fft'] / r[k + '_fe'] - 1:+.1%} ({r[k + '_mesh_change']:+.1%})" for k in KEYS) + " |")
    (HERE / "results" / "dataset_check.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
