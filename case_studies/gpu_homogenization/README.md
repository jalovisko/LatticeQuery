# GPU homogenization of lattice unit cells

First step of a case study connecting LatticeQuery with numerical methods and
machine learning on NVIDIA CUDA-X libraries:

1. **Generate** lattice unit cells as voxel fields (LatticeQuery's implicit backend, Warp).
2. **Compute** their effective elastic properties with FFT-based homogenization (cuFFT via CuPy). *This folder.*
3. **Sample** a dataset of 2,100 cells over all 14 LatticeQuery topologies. *Done, see below.*
4. **Learn** a surrogate model from cell parameters to properties (cuML or PyTorch). *Next.*
5. **Design** graded lattices that match a target stiffness field, and export them with `lq.implicit`. *Next.*
6. **Validate** selected designs with full simulations and printed specimens. *Next.*

## What it does

`homogenize.py` computes the effective 6x6 stiffness matrix of a periodic unit
cell given as a voxel grid of solid volume fractions. It solves the cell
problem with the Fourier-Galerkin method and conjugate gradients
(Zeman et al. 2010; de Geus et al. 2017):

* the strain is the prescribed macroscopic strain plus a periodic, compatible fluctuation;
* compatibility is enforced by an orthogonal projection applied in Fourier space, so each CG iteration costs one forward and one inverse FFT of the six stress components;
* the six load cases are solved together as one batch, which keeps the GPU busy with large FFTs;
* voids are a very compliant phase (`void_stiffness`, default 1e-3 of the solid);
* everything is computed in float64. In float32, CG stalls or diverges at realistic stiffness contrasts.

The same code runs on the CPU with NumPy when CuPy or a GPU is not available.

`microstructures.py` voxelises periodic cells: gyroid, Schwartz P and
Schwartz D sheets (the same formulas as `lq.implicit`), beam cells from
LatticeQuery's own unit-cell definitions (struts and nodes, including the parts
of neighbouring cells that reach in), and laminates for validation.

## Running it

```bash
pip install -r case_studies/gpu_homogenization/requirements.txt   # CuPy; optional
cd case_studies/gpu_homogenization
python validate.py            # about 2 minutes on an RTX 5080; --quick for a smoke test
python dataset.py             # 2,100 cells, about 65 minutes; resumes if interrupted
python analyze_dataset.py     # summary table and plot of the dataset
pytest                        # fast CPU checks
```

```python
import microstructures as ms
from homogenize import homogenize

r = homogenize(ms.gyroid_sheet(65, thickness=0.1))
r.C                        # 6x6 effective stiffness (Voigt, solid E = 1)
r.young_modulus((1, 1, 1)) # directional Young's modulus
r.zener_ratio()            # 1 for an isotropic material
```

## Results

Full output: [`results/validation.md`](results/validation.md). Summary, on an RTX 5080 with 65^3 grids:

| Check | Result |
|---|---|
| Laminate vs. exact (Backus) solution | agrees to 1e-14 |
| Gyroid vs. Hashin-Shtrikman upper bounds | bulk and shear moduli within the bounds |
| Gyroid cubic symmetry | exact up to voxel sampling (4e-5) |
| Grid convergence, gyroid E | 65^3 is within 1.1% of 129^3 |
| GPU vs. CPU | same result (1.7e-14), GPU 18x faster at 33^3 |
| Simple cubic struts vs. slender-beam theory | 8-12% stiffer, as expected from the stiff nodes and the void phase |
| Speed | 2.2 s per cell at 65^3, 24 s at 129^3 |

![Stiffness of sheet TPMS against density](results/density_sweep.png)

A first sweep of 18 cells (`results/density_sweep.csv`) gives Gibson-Ashby
exponents E/E_s ~ rho^n of n = 1.3 for the gyroid and 1.2-1.5 for Schwartz P,
with the gyroid nearly isotropic (Zener ratio 1.16) and Schwartz P strongly
direction-dependent. These are yet to be compared with published values. This
sweep uses void stiffness 1e-3; the dataset below uses 1e-4 and gives n = 1.5
for the gyroid. Neither is reliable at low density: see the warning below.

## Dataset

> **Do not train on this dataset yet.** A finite-element check
> ([`../high_order_meshing`](../high_order_meshing)) found it 8-18% too soft for
> thin sheets, and far too stiff (up to 2.9 times) for thin beam cells in
> directions where they are very compliant. It needs to be recomputed.

`results/dataset.csv`: 150 cells for each of the 14 topologies, 2,100 in all,
sampled with Latin hypercube sampling over sheet thickness (0.04-0.25 of the
cell), strut radius (0.04-0.12), node-to-strut radius ratio (1-1.5) and, for
tcubic and rco, truncation (0.15-0.85). Each row holds the parameters, the
density, the 21 independent entries of the stiffness matrix, directional
Young's moduli and the bulk and shear moduli. Grid 49^3, void stiffness 1e-4,
1.9 s per cell on average.

Every row is finite and its stiffness matrix positive definite. Cells that
should be cubic are cubic; bccz, fccz and sfcc are not, as their geometry
says. The scaling exponents follow known mechanics: struts loaded along their
axis give n near 1 (cubic along [100], bcc along [111]), and bending-dominated
loading gives n near 2 (bcc along [100], diamond). Full table:
[`results/dataset_summary.md`](results/dataset_summary.md).

![Dataset overview](results/dataset_overview.png)

## Limitations

* **Grid.** The grid error grows as features get thinner and voids softer. With 49^3 and voids at 1e-4, sheets are 2% too soft at thickness 0.24 and 8-18% at 0.05.
* **Void stiffness.** Softer voids are not automatically better. Stiff voids carry load, which dominates in very compliant cells; soft voids amplify the grid error. For the gyroid at t = 0.1, finite elements with empty voids give E = 0.1124; here 65^3 gives 0.1110 with 1e-3 and 0.1075 with 1e-4. Refine the grid along with softer voids, or use a discretisation that handles voids better, such as the rotated or staggered schemes of Willot (2015) and Schneider et al. (2016).
* **Odd grid sizes.** On even grids the Nyquist mode cannot be made compatible and is dropped, which costs accuracy at sharp interfaces (0.5% on a laminate at 64^3). Use odd sizes such as 65 or 97.
* **Memory.** 129^3 needs about 10 GB of GPU memory.
* **Periodic cells.** Homogenization assumes the cell repeats indefinitely. That holds well inside a part, less so near its boundary or where grading changes quickly from cell to cell.
* **Geometry.** The cells are voxelised here with the formulas of `lq.implicit`, not by calling it. Exposing the fields from `lq.implicit` would let any of its lattices, including beam lattices, be homogenized directly.

## Next steps

1. Recompute the dataset with the finite-element solver in `../high_order_meshing`, which found the errors above.
2. Train a surrogate model on the dataset, with uncertainty (Gaussian process in cuML, or a small neural network).
3. Optimise the per-cell grading of a part for a target stiffness field and generate it with `lq.implicit`.
