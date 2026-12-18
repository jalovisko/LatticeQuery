"""Check rows of the FFT homogenization dataset against Tet10 finite elements.

    python check_dataset.py [--per-topology 3]

Takes thin, medium and thick cells of every topology from
../gpu_homogenization/results/dataset.csv, recomputes them with empty voids on
adaptive body-fitted meshes, and writes results/dataset_check.csv and .md.
"""

import argparse
import csv
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np

import fields
from adapt import adapt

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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-topology", type=int, default=3)
    ap.add_argument("--tol", type=float, default=0.015)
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
            start = time.perf_counter()
            _, _, history = adapt(f, int(np.clip(np.ceil(2 / size), 12, 44)), tol=args.tol)
            last = history[-1]
            rec = dict(id=row["id"], size=size, density_fft=float(row["density"]), density_fe=last["density"],
                       dofs=last["dofs"], steps=len(history), estimate=last["discretisation"] + last["geometry"],
                       seconds=time.perf_counter() - start)
            for k in KEYS:
                rec |= {f"{k}_fft": float(row[k]), f"{k}_fe": last[k]}
            out.append(rec)
            print(f"{row['id']:15s} size {size:.3f} rho {rec['density_fft']:.4f}/{rec['density_fe']:.4f}  "
                  + "  ".join(f"{k} {rec[k + '_fft'] / rec[k + '_fe'] - 1:+.1%}" for k in KEYS)
                  + f"  estimate {rec['estimate']:.3f}  dofs {rec['dofs']}  steps {rec['steps']}"
                  + f"  dihedral {last['min_dihedral']:.1f}  {rec['seconds']:.0f} s", flush=True)

    with open(HERE / "results" / "dataset_check.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    lines = ["# FFT dataset against Tet10 finite elements\n",
             "FFT: 49^3 voxels, void stiffness 1e-4. FE: empty voids, adaptive mesh refined until the "
             f"estimated stiffness error, summed over the six eigenmodes, is below {args.tol:g}. "
             "The modulus columns give FFT / FE - 1. Size is the sheet thickness or strut diameter (cell = 1).\n",
             "| cell | size | density FFT / FE | " + " | ".join(KEYS) + " | estimate | unknowns | time (s) |",
             "|" + "---|" * 9]
    for r in out:
        lines.append(f"| {r['id']} | {r['size']:.3f} | {r['density_fft']:.4f} / {r['density_fe']:.4f} | "
                     + " | ".join(f"{r[k + '_fft'] / r[k + '_fe'] - 1:+.1%}" for k in KEYS)
                     + f" | {r['estimate']:.3f} | {r['dofs']} | {r['seconds']:.0f} |")
    (HERE / "results" / "dataset_check.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
