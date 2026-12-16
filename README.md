# LatticeQuery - An open-source software for modeling of lattice structures

[![DOI](https://zenodo.org/badge/291864023.svg)](https://zenodo.org/badge/latestdoi/291864023)

The tool allows modeling of heterogeneous lattice structures, both beam-based and surface-based. The tool is based on the [CadQuery GUI](https://github.com/CadQuery/CQ-editor.git) editor which allows parametric modeling with [OpenCASCADE](https://www.opencascade.com/) and PyQT and supports Linux, Windows and MacOS.

Project website: [letovnn.com/latticequery](https://letovnn.com/latticequery/)

For the CadQuery documentation, please address [its repository](https://github.com/CadQuery/cadquery) and [official documentation](https://cadquery.readthedocs.io/en/latest/).

For the description of the methodology, the [corresponding research paper](https://doi.org/10.1093/jcde/qwac076) is suggested.

## 1. Installation

### 1.1. Requirements

- Python 3.10–3.12 (Python 3.13+ is not yet supported by the `cadquery` dependency)
- pip

### 1.2. Linux (Debian / Ubuntu)

Install system libraries required by Qt and Python:

```bash
sudo apt update && sudo apt install -y \
  python3 python3-pip python3-venv \
  libgl1 libglu1-mesa \
  libx11-xcb1 libxcb-icccm4 libxcb-image0 libxcb-keysyms1 \
  libxcb-randr0 libxcb-render-util0 libxcb-xinerama0 \
  libxkbcommon-x11-0
```

Then install LatticeQuery:

```bash
python3 -m venv venv
source venv/bin/activate
pip install -e .
python run.py
```

### 1.3. Linux (Arch Linux)

```bash
sudo pacman -S --needed python python-pip mesa glu libx11 libxcb \
  xcb-util-wm xcb-util-image xcb-util-keysyms xcb-util-renderutil libxkbcommon
```

```bash
python -m venv venv
source venv/bin/activate
pip install -e .
python run.py
```

### 1.4. macOS

```bash
python3 -m venv venv
source venv/bin/activate
pip install -e .
python run.py
```

### 1.5. Windows

```bat
python -m venv venv
venv\Scripts\activate
pip install -e .
python run.py
```

You can also use the binary versions in the [latest release](https://github.com/jalovisko/LatticeQuery/releases/latest).

### 1.6. Optional: implicit (GPU) backend

To use the faster mesh-based backend described in [section 3](#3-implicit-backend-experimental), install the `implicit` extra, which adds [NVIDIA Warp](https://github.com/NVIDIA/warp):

```bash
pip install -e ".[implicit]"
```

An NVIDIA GPU is used when available. Without one, the same code runs on the CPU, only slower.

## 2. Usage

Most of the functionality is located in the `lq` folder (stands for 'LatticeQuery'). Within the installed virtual environment, run the main Python script as follows:

```bash
python run.py
```

Linux (Wayland): if you are running a Wayland compositor, Qt may need to be forced to use the XCB (X11) backend:

```bash
QT_QPA_PLATFORM=xcb python run.py
```

This is set automatically when launching via `run.py`, so you only need the explicit override if you experience display issues.

The topologies that are implemented include:
* Beam-based
  * Simple cubic
  * BCC
  * FCC
  * S-FCC
  * BCCz
  * FCCz
  * S-FCCz
  * FBCC
  * S-FBCC
  * S-FBCCz
  * Diamond
  * Rhombicuboctahedron
  * Truncated cube
* TPMS
  * Gyroid
  * Schwarz 'Primitive' (P)
  * Schwarz 'Diamond' (D)

For example, modeling of a heterogeneous Schwarz P lattice with the thickness linearly changing from 0.1 to 7 is possible as follows
```python
# Python
import cadquery as cq
from lq.topologies.schwartz import schwartz_p_heterogeneous_lattice
cq.Workplane.schwartz_p_heterogeneous_lattice = schwartz_p_heterogeneous_lattice

# BEGIN USER INPUT
unit_cell_size = 4
Nx = 10
Ny = 10
Nz = 10
min_thickness = 0.1
max_thickness = 7
# END USER INPUT

schwartz = schwartz_p_heterogeneous_lattice(unit_cell_size, min_thickness, max_thickness,
                                      Nx, Ny, Nz
                                      )
```
As you can see, a single function handles requires geometric arguments and handles all the modeling. The result is the following:
![Heterogeneous Schwartz P lattice](/screenshots/hetero-schwartz.png)

## 3. Implicit backend (experimental)

The `lq.implicit` package is a second way to generate the same lattices, aimed at 3D printing. Instead of building exact CAD geometry with OpenCASCADE, it describes the lattice as a distance field, samples it on a voxel grid (on the GPU when available) and turns it into a closed triangle mesh with marching cubes. Lattices that take minutes or fail with CadQuery are generated in about a second.

Every topology in `lq.topologies` has an implicit version with the same name and arguments, so switching is usually a change of import:

```python
from lq.implicit import schwartz_p_heterogeneous_lattice

# 5 x 5 x 5 cells of 10 mm, thickness from 0.5 to 2 mm, for a 0.2 mm printer
result = schwartz_p_heterogeneous_lattice(10, 0.5, 2, 5, 5, 5,
                                          printer_resolution = 0.2)
show_object(result)
```

Available functions: `bcc_heterogeneous_lattice`, `fcc_heterogeneous_lattice`, `fbcc_heterogeneous_lattice`, `cubic_heterogeneous_lattice`, `diamond_heterogeneous_lattice`, `tco_heterogeneous_lattice`, `tcubic_heterogeneous_lattice`, `rco_heterogeneous_lattice`, `fcc_martensite`, `cylinder` (conformal tire lattice), `gyroid_heterogeneous_lattice`, `gyroid_homogeneous_lattice`, `schwartz_p_heterogeneous_lattice`, `schwartz_d_heterogeneous_lattice`, `transition_layer` (gyroid to Schwarz P), and `beam_lattice` for any custom set of struts, such as a Voronoi lattice.

### 3.1. Resolution

Each function also takes these keyword arguments:

* `printer_resolution`: the mesh is never made finer than this, since smaller details cannot be printed. Recommended.
* `voxel_size`: set the grid spacing exactly instead.
* `device`: `"cuda:0"` or `"cpu"`. By default the GPU is used, falling back to the CPU if it is missing or out of memory.

By default the voxel size is the thinnest sheet thickness / 3, or the thinnest strut diameter / 4, limited by `printer_resolution`. Smaller voxels give a more accurate surface but much larger files: halving the voxel size roughly quadruples the number of triangles.

### 3.2. In the editor

The results show up in the viewer like any CadQuery object and can be exported to STL from the object tree. STEP export is disabled for them, because a mesh has no exact geometry. A mesh can also be saved directly with `result.write_stl("lattice.stl")`.

### 3.3. Differences from the CadQuery versions

* The output is a mesh, not a B-rep: use the CadQuery versions when you need STEP files or further CAD operations.
* Sheet thickness varies continuously between cell centres instead of stepping from cell to cell.
* Struts and nodes are round: nodes are spheres, and strut ends are rounded, so struts join smoothly even without nodes. The square-section struts of `changing_cross_section.py` are not supported.
* The gyroid to Schwarz P transition is a single connected mesh with its corner at the origin, instead of three separate parts.
* The conformal `cylinder` returns one mesh instead of the three parts (arcs, radials, axials).
* At the default resolution, sheets come out about 2% thinner and struts have about 5% less volume than the exact geometry.

## 4. Other examples
This and many more examples of the implementation are located in the `lattice_scripts` directory.
An example is a Python script that can be imported from within the editor (the window you see when running `run.py`).
These examples include the geometric modeling of:
* A homogeneous gyroid lattice (`gyroid.py`)
* A conformal heterogeneous lattice filling a cylindrical tube (`tire.py`)
* A heterogeneous FCC lattice with the linearly changing beam thickness (`FCC_heterogeneous_lattice.py`)
* A heterogeneous BCC lattice with the beam thickness changing according to the parabolic distribution (`BCC_heterogeneous_lattice.py`)
* A heterogeneous FCC lattice with the beam cross-section gradually changing from square to circle (`changing_cross_section.py`)
* A heterogeneous diamond lattice with the linearly changing beam thickness (`diamond.py`)
* A heterogeneous FBCC lattice with the linearly changing beam thickness (`FBCC_heterogeneous_lattice.py`)
* A heterogeneous gyroid lattice with the linearly changing thickness (`heterogeneous_gyroid.py`)
* A heterogeneous Schwarz D and P lattices with the linearly changing thickness (`heterogeneous_schwartz.py`)
* A heterogeneous Schwarz D lattice with the thickness changing according to the periodic sine distribution (`schwartz-d.py`)

Scripts starting with `implicit_` use the implicit backend, one for each topology (`implicit_bcc.py`, `implicit_gyroid.py`, `implicit_tire.py`, ...). `implicit_voronoi.py` also needs `scipy`.

The speed of the implicit backend can be measured with `benchmarks/gyroid_implicit_vs_cadquery.py`, and its tests run with `pytest tests/test_implicit.py`.


## 5. Known issues
Sometimes the modeling would fail with an error like `Brep: command not done`. This is often solved by passing a float argument to the function rather than an integer one. You can also try to increase the unit cell size, let's say, 10 times, and then scale it down 10 times, or increasing the mesh density.

The connection between some of the TPMS based topologies seems abrupt and has gaps in some cases. This effect should be investigated further.

The implicit backend is experimental:
* Meshes can be very large (tens of millions of triangles for big lattices at fine resolution). Use `printer_resolution` to keep them manageable.
* Grids are limited to about 400 million voxels; increase `voxel_size` for larger parts.
* Cutting sheet lattices at the bounding box can leave small loose pieces at the edges. Check the mesh in your slicer before printing.
* With truncation varying between layers, the RCO layers may not connect to each other.
