"""Summarise the homogenization dataset.

    python analyze_dataset.py [results/dataset.csv]

Writes results/dataset_summary.md and results/dataset_overview.png: the
stiffness of every topology against density along [100] and [111], and the
Gibson-Ashby fit E / E_s = C rho^n for each.
"""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

OUT = Path(__file__).parent / "results"


def load(path):
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except ValueError:
                pass
    return rows


def main():
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "dataset.csv"
    rows = load(path)
    by_topology = defaultdict(list)
    for r in rows:
        by_topology[r["topology"]].append(r)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(by_topology)
    colours = plt.cm.tab20(np.linspace(0, 1, 20))[: len(names)]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    table = []
    for name, colour in zip(names, colours):
        d = by_topology[name]
        rho = np.array([r["density"] for r in d])
        e100 = np.array([min(r["E100"], r["E010"], r["E001"]) for r in d])
        e_max = np.array([max(r["E100"], r["E010"], r["E001"]) for r in d])
        e111 = np.array([r["E111"] for r in d])
        fits = [np.polyfit(np.log(rho), np.log(e), 1) for e in (e100, e111)]
        table.append([name, len(d), f"{rho.min():.3f}-{rho.max():.3f}",
                      f"{np.exp(fits[0][1]):.3f}", f"{fits[0][0]:.2f}",
                      f"{np.exp(fits[1][1]):.3f}", f"{fits[1][0]:.2f}",
                      f"{np.median(e111 / e100):.2f}",
                      "yes" if np.median(e_max / e100) > 1.01 else "no",
                      f"{np.mean([r['seconds'] for r in d]):.1f}"])
        # Truncated cells have a second parameter, so they are points, not curves.
        truncated = d[0]["truncation"] != ""
        style = dict(ls="none", marker=".", ms=3) if truncated else dict(ls="-" if d[0]["family"] == "sheet" else ":")
        order = np.argsort(rho)
        for ax, y in zip(axes, (e100, e111, e111 / e100)):
            ax.plot(rho[order], y[order], color=colour, label=name, **style)
    for ax in axes:
        ax.set_yscale("log")
    for ax in axes[:2]:
        ax.set_xscale("log")
    for ax, title in zip(axes, ("E along the softest axis", "E along [111]", "anisotropy E[111] / E[100]")):
        ax.set_title(title)
        ax.set_xlabel("relative density")
        ax.grid(True, which="both", alpha=0.3)
    axes[0].set_ylabel("E / E_s")
    axes[2].axhline(1, color="k", lw=0.8)
    axes[2].legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "dataset_overview.png", dpi=140)

    header = ["topology", "cells", "density", "C [100]", "n [100]", "C [111]", "n [111]",
              "median E111/E100", "not cubic", "s / cell"]
    lines = [f"# Dataset summary\n\n{len(rows)} cells from `{path.name}`, grid {int(rows[0]['grid'])}^3, "
             f"void stiffness {rows[0]['void_stiffness']:g}. Fits: E / E_s = C rho^n; "
             "[100] is the softest of the three axes. For tcubic and rco the fit mixes "
             "all truncations, so it is only a rough guide.\n",
             "| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    lines += ["| " + " | ".join(str(c) for c in row) + " |" for row in table]
    (OUT / "dataset_summary.md").write_text("\n".join(lines) + "\n\n![Overview](dataset_overview.png)\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
