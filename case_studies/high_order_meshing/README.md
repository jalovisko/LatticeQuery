# High-order meshing of lattice unit cells

Body-fitted tetrahedral meshes of LatticeQuery unit cells, linear (Tet4) or
curved quadratic (Tet10), and a finite-element solver that computes their
effective stiffness with truly empty voids. It asks whether high-order meshing
is worth adding to LatticeQuery, and checks the FFT results in
[`../gpu_homogenization`](../gpu_homogenization).

## Method

* `fields.py`: signed fields of the cells, the same geometry as `lq.implicit`. Beam cells can have blended (rounded) joints.
* `mesher.py`: isosurface stuffing (Labelle and Shewchuk 2007) on a periodic background grid. Opposite cell faces are the same vertices, so the mesh is periodic by construction. Mid-edge nodes on the surface are projected onto it.
* `adapt.py`: solver-aware adaptivity. Solve, estimate the error of every element, refine the background grid where it is largest (longest-edge bisection), mesh again. The estimate combines the discretisation error (Zienkiewicz-Zhu) with the geometry error: the gap between mesh and true surface times the strain energy there. Chamfered joints are therefore refined only as far as they matter.
* `fem.py`: periodic homogenization, element by element with conjugate gradients, on the GPU (CuPy) or CPU.

No external mesher is needed.

## Running it

```bash
pip install -r case_studies/high_order_meshing/requirements.txt   # CuPy is optional
cd case_studies/high_order_meshing
pytest                     # CPU checks
python validate.py         # convergence study; also writes results/gyroid.vtu for ParaView
python check_dataset.py    # 42 cells of the FFT dataset against finite elements, about 45 minutes
```

```python
import fields
from adapt import adapt
from fem import homogenize
from mesher import mesh_cell

r = homogenize(mesh_cell(fields.gyroid(0.1), 16))         # uniform quadratic mesh
r.C, r.young_modulus((1, 1, 1))

bcc = fields.lattice("bcc", radius=0.08, node_radius=0.1)
r, mesh, history = adapt(bcc, n=14, tol=0.015)            # adaptive, for sharp joints
```

## Linear, quadratic and adaptive

![Convergence](results/convergence.png)

Numbers: [`results/convergence.md`](results/convergence.md). Only the rod has an
exact reference; the others are compared with their quadratic mesh with the
most unknowns, so errors close to that mesh look smaller than they are.

* **Smooth cells:** uniform quadratic meshes are enough. For the gyroid, 35,000 unknowns give 0.3% error; linear elements still have 1.4% with 149,000. Adaptivity adds nothing here.
* **Sharp joints:** uniform meshes, linear or quadratic, converge slowly and erratically, because each one chamfers the creases differently. E[100] of bcc is still 3-5% too high with 340,000-470,000 unknowns. Adaptive meshes reach 2% with 57,000 and 1% with about 200,000, and two different starting grids gave the same limit.
* **Blended joints:** easier for both, and adaptive meshes need several times fewer unknowns. The blend adds material (density 0.125 instead of 0.119), so it is a slightly different part.

## Check of the FFT dataset

Three cells per topology, on adaptive meshes: [`results/dataset_check.md`](results/dataset_check.md).
The dataset (49^3 voxels, void stiffness 1e-4) has two separate errors:

* **Too soft where features are thin.** Sheets are 8-18% too soft at thickness 0.05, about 4% at 0.14 and 2% at 0.24.
* **Too stiff where the lattice itself is very compliant.** There the artificial void stiffness carries part of the load: +60% for thin bcc along [100], +143% for thin sfcc and +188% for thin cubic along [111].

Both occur in thin beam cells, where they partly cancel. For medium and thick
struts the errors are typically 3%, up to 7%, except for the weak directions of
medium sfcc and cubic (12-19%).

## Limitations

* The error estimate is an estimate, not a bound.
* Five of the 42 cells (tco and rco) stopped at the limit of 1.5 million unknowns, with estimates of 1.5-2.7% instead of 1.5%.
* Stress at a sharp joint is infinite in theory, so refinement does not make it settle. Use blended joints for strength or fatigue.
* Smallest dihedral angles are usually 7-20 degrees, but 2-5 degrees in a few adaptive meshes. The angle guarantee of the original paper does not apply, because of the simpler prism rule and the graded background grid.
* Features thinner than about one background cube can be missed. Start with two cubes per thickness.
* Adaptive beam cells take 10 s to 5 minutes each, about 70 s on average; much of it is meshing on the CPU.
* The periodic mesh does not have flat cell faces, and there is no export to FE packages yet (only `.vtu`).

## Next steps

1. Recompute the dataset with this solver: minutes for the sheets, about 33 hours for the beams at this accuracy.
2. Flat outer faces and export to FE packages, then consider it for LatticeQuery itself.
