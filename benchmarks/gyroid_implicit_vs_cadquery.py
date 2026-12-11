"""Benchmark: gyroid lattice -> STL with the implicit (Warp) backend vs the
existing CadQuery B-rep backend.

    PYTHONPATH=. python benchmarks/gyroid_implicit_vs_cadquery.py [--cq-max N] [--out DIR]

CadQuery time includes building the B-rep and exporting the STL, since STL is
the end product for printing. Implicit time includes field evaluation,
marching cubes, copying to the host and writing the STL (kernels are compiled
in a warm-up run first).

NOTE: on master (CadQuery 2.7 / OCP 7.8.1) lq.topologies.gyroid returns an
empty compound (volume 0), so CadQuery timings are not meaningful until
that is fixed. CadQuery runs are therefore off by default (--cq-max 0).
"""

import argparse
import tempfile
import time
from pathlib import Path

from lq.implicit import gyroid_heterogeneous_lattice as implicit_gyroid
from lq.implicit._device import resolve_device

L, T_MIN, T_MAX = 20.0, 1.0, 2.0
SIZES = [1, 2, 3, 4, 6, 8, 12, 16]


def time_implicit(n, out, device):
    t0 = time.perf_counter()
    m = implicit_gyroid(L, T_MIN, T_MAX, n, n, n, device=device)
    m.write_stl(out / f"implicit_{n}.stl")
    return time.perf_counter() - t0, m.n_triangles, m.is_watertight()


def time_cadquery(n, out):
    import cadquery as cq
    from lq.topologies.gyroid import gyroid_heterogeneous_lattice as cq_gyroid

    t0 = time.perf_counter()
    wp_ = cq_gyroid(L, T_MIN, T_MAX, n, n, n)
    cq.exporters.export(wp_, str(out / f"cadquery_{n}.stl"))
    return time.perf_counter() - t0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cq-max", type=int, default=0, help="largest N to run CadQuery for (slow)")
    ap.add_argument("--device", default=None)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()

    out = args.out or Path(tempfile.mkdtemp(prefix="lq_bench_"))
    out.mkdir(parents=True, exist_ok=True)
    device = resolve_device(args.device)
    implicit_gyroid(L, T_MIN, T_MAX, 1, 1, 1, device=device)  # warm-up / JIT

    print(f"device={device}  cell={L}  thickness {T_MIN}->{T_MAX}  STLs in {out}")
    print(f"{'N^3':>8} {'implicit s':>11} {'triangles':>11} {'closed':>7} {'cadquery s':>11}")
    for n in SIZES:
        try:
            ti, tris, closed = time_implicit(n, out, device)
            ti = f"{ti:.2f}"
        except MemoryError as e:
            ti, tris, closed = "-", 0, "-"
            print(f"  ({n}^3: {e})")
        tc = f"{time_cadquery(n, out):.2f}" if n <= args.cq_max else "-"
        print(f"{n**3:>8} {ti:>11} {tris:>11} {str(closed):>7} {tc:>11}")


if __name__ == "__main__":
    main()
