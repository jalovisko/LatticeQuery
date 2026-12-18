# High-order meshing of lattice unit cells

Body-fitted tetrahedral meshes of LatticeQuery unit cells, linear (Tet4) or
curved quadratic (Tet10), and a finite-element solver that computes their
effective stiffness with truly empty voids. It asks whether high-order meshing
is worth adding to LatticeQuery, and checks the FFT results in
[`../gpu_homogenization`](../gpu_homogenization).

## Method

* `fields.py`: signed fields of the cells, the same geometry as `lq.implicit`. Beam cells can have blended (rounded) joints.
* `mesher.py`: isosurface stuffing (Labelle and Shewchuk 2007) on a periodic background grid. Opposite cell faces are the same vertices, so the mesh is periodic by construction. Mid-edge nodes on the surface are projected onto it.
* `fem.py`: periodic homogenization, element by element with conjugate gradients, on the GPU (CuPy) or CPU.

No external mesher is needed.

## Running it

```bash
pip install -r case_studies/high_order_meshing/requirements.txt   # CuPy is optional
cd case_studies/high_order_meshing
pytest                     # CPU checks
python validate.py         # convergence study; also writes results/gyroid.vtu for ParaView
python check_dataset.py    # 42 cells of the FFT dataset against finite elements
```

```python
import fields
from fem import homogenize
from mesher import mesh_cell

r = homogenize(mesh_cell(fields.gyroid(0.1), n=16, order=2))
r.C, r.young_modulus((1, 1, 1))
```

## Linear against quadratic

![Convergence](results/convergence.png)

Numbers: [`results/convergence.md`](results/convergence.md). Only the rod has an
exact reference; the others are compared with their finest quadratic mesh.

* **Smooth cells:** quadratic elements win clearly. For the gyroid, 35,000 unknowns give 0.3% error; linear elements still have 1.4% with 149,000.
* **Sharp joints:** the advantage mostly disappears. The mesher chamfers creases that do not follow the background grid, by a different amount for each grid size, so E[100] of bcc varies by 7% over n = 16-40.
* **Blended joints:** the variation drops to 2% (blend 0.02). The blend adds material (density 0.125 instead of 0.119), so it is a slightly different part.

## Check of the FFT dataset

Three cells per topology: [`results/dataset_check.md`](results/dataset_check.md).
The dataset (49^3 voxels, void stiffness 1e-4) has two separate errors:

* **Too soft where features are thin.** Sheets are 8-18% too soft at thickness 0.05, about 4% at 0.14 and 2% at 0.24. The finite-element values change by 0.1% or less between meshes.
* **Too stiff where the lattice itself is very compliant.** There the artificial void stiffness carries part of the load: +48% for thin bcc along [100], +139% for thin sfcc and +185% for thin cubic along [111].

For thick struts the two methods mostly agree within a few percent, which is
also the finite elements' own uncertainty for sharp joints (typically 1%, up to 8%).

## Limitations

* Sharp creases are chamfered, not resolved, so stresses at joints cannot be trusted. Stiffness converges slowly there.
* The smallest dihedral angles are 14-36 degrees in the study above, but 8 degrees has been seen. The angle guarantee of the original paper does not apply, because cut prisms are split by a simpler rule.
* Features thinner than about one background cube can be missed. Use at least two cubes per thickness.
* The background grid is uniform, with no adaptivity yet.
* The periodic mesh does not have flat cell faces, and there is no export to FE packages yet (only `.vtu`).

## Next steps

1. Recompute the dataset with this solver.
2. Represent creases, or refine near them, guided by an error estimate.
3. Flat outer faces and export to FE packages, then consider it for LatticeQuery itself.
