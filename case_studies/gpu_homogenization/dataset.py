"""Generate a dataset of homogenized lattice unit cells.

    python dataset.py [--per-topology 150] [--grid 49] [--void 1e-4] [--out results/dataset.csv]

Samples the parameters of every LatticeQuery topology with Latin hypercube
sampling, voxelises the periodic unit cell and computes its effective
stiffness. Rows are appended as they are computed, so an interrupted run
continues where it stopped. Sizes are relative to the unit cell (cell = 1),
stiffness to the solid's Young's modulus (nu = 0.3).
"""

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))  # repository root

import lq.implicit.cells as lqc  # noqa: E402  (unit-cell definitions)

import microstructures as ms  # noqa: E402
from homogenize import cp, default_xp, homogenize  # noqa: E402
from validate import bulk_shear  # noqa: E402

# Parameter ranges. The lower limits keep the thinnest feature at least
# 2 voxels across on a 49^3 grid.
THICKNESS = (0.04, 0.25)       # sheet thickness
RADIUS = (0.04, 0.12)          # strut radius
NODE_RATIO = (1.0, 1.5)        # node radius / strut radius
TRUNCATION = (0.15, 0.85)

SHEETS = {"gyroid": ms.gyroid_sheet, "schwartz_p": ms.schwartz_p_sheet, "schwartz_d": ms.schwartz_d_sheet}
BEAMS = {
    "bcc": lambda t: lqc._bcc_cell("bcc"),
    "bccz": lambda t: lqc._bcc_cell("bccz"),
    "fcc": lambda t: lqc._fcc_cell("fcc"),
    "fccz": lambda t: lqc._fcc_cell("fccz"),
    "sfcc": lambda t: lqc._fcc_cell("sfcc"),
    "fbcc": lambda t: lqc._fbcc_cell("fbcc"),
    "cubic": lambda t: lqc._cubic_cell(),
    "diamond": lambda t: lqc._diamond_cell(),
    "tco": lambda t: lqc._tco_cell(),
    "tcubic": lqc._tcubic_cell,
    "rco": lqc._rco_cell,
}
TRUNCATED = {"tcubic", "rco"}
# Upper triangle of the 6x6 Voigt stiffness (order 11, 22, 33, 23, 13, 12).
C_KEYS = [f"C{i + 1}{j + 1}" for i in range(6) for j in range(i, 6)]


def latin_hypercube(n, dims, rng):
    """n points in [0, 1)^dims, one per stratum in every dimension."""
    u = (rng.random((n, dims)) + np.arange(n)[:, None]) / n
    for d in range(dims):
        u[:, d] = rng.permutation(u[:, d])
    return u


def scale(u, lo_hi):
    lo, hi = lo_hi
    return lo + (hi - lo) * u


def samples(per_topology, seed=0):
    rng = np.random.default_rng(seed)
    for name in SHEETS:
        for k, u in enumerate(latin_hypercube(per_topology, 1, rng)):
            yield dict(id=f"{name}-{k}", topology=name, family="sheet", thickness=scale(u[0], THICKNESS))
    for name in BEAMS:
        dims = 3 if name in TRUNCATED else 2
        for k, u in enumerate(latin_hypercube(per_topology, dims, rng)):
            row = dict(id=f"{name}-{k}", topology=name, family="beam", strut_radius=scale(u[0], RADIUS),
                       node_ratio=scale(u[1], NODE_RATIO))
            if name in TRUNCATED:
                row["truncation"] = scale(u[2], TRUNCATION)
            yield row


def voxelise(row, n, xp):
    if row["family"] == "sheet":
        return SHEETS[row["topology"]](n, row["thickness"])
    struts, nodes = BEAMS[row["topology"]](row.get("truncation"))
    r = row["strut_radius"]
    return ms.beam_cell(struts, r, nodes, r * row["node_ratio"], n=n, xp=xp)


FIELDS = (["id", "topology", "family", "thickness", "strut_radius", "node_ratio", "truncation", "density"]
          + C_KEYS + ["E100", "E010", "E001", "E111", "K", "G", "grid", "void_stiffness", "iterations", "seconds"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-topology", type=int, default=150)
    ap.add_argument("--grid", type=int, default=49)
    ap.add_argument("--void", type=float, default=1e-4)
    ap.add_argument("--only", nargs="*", help="topologies to run (default: all)")
    ap.add_argument("--out", type=Path, default=Path(__file__).parent / "results" / "dataset.csv")
    args = ap.parse_args()
    if args.grid % 2 == 0:
        sys.exit("Use an odd grid size (see README).")

    xp = default_xp()
    args.out.parent.mkdir(exist_ok=True)
    done = set()
    if args.out.exists():
        with open(args.out) as fh:
            done = {r["id"] for r in csv.DictReader(fh)}
    todo = [r for r in samples(args.per_topology) if r["id"] not in done
            and (not args.only or r["topology"] in args.only)]
    print(f"{len(done)} cells done, {len(todo)} to go on {'GPU' if xp is cp else 'CPU'}", flush=True)

    new_file = not args.out.exists()
    with open(args.out, "a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=FIELDS)
        if new_file:
            writer.writeheader()
        t_start = time.perf_counter()
        for k, row in enumerate(todo):
            phi = voxelise(row, args.grid, xp)
            r = homogenize(phi, void_stiffness=args.void, xp=xp)
            K, G = bulk_shear(r.C)
            row.update(density=r.volume_fraction, K=K, G=G, grid=args.grid, void_stiffness=args.void,
                       iterations=max(r.iterations), seconds=round(r.seconds, 2),
                       E100=r.young_modulus((1, 0, 0)), E010=r.young_modulus((0, 1, 0)),
                       E001=r.young_modulus((0, 0, 1)), E111=r.young_modulus((1, 1, 1)))
            row.update({key: r.C[i, j] for key, (i, j) in zip(C_KEYS, [(i, j) for i in range(6) for j in range(i, 6)])})
            writer.writerow(row)
            fh.flush()
            if (k + 1) % 25 == 0 or k + 1 == len(todo):
                rate = (time.perf_counter() - t_start) / (k + 1)
                print(f"{k + 1}/{len(todo)}  {rate:.1f} s/cell  about {rate * (len(todo) - k - 1) / 60:.0f} min left", flush=True)


if __name__ == "__main__":
    main()
