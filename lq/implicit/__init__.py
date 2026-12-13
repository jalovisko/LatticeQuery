"""Implicit (field-based) lattice backend, GPU-accelerated with NVIDIA Warp.

Lattices are described as scalar fields, sampled on a voxel grid (on the GPU
when available, otherwise on the CPU) and meshed with marching cubes. The
output is a triangle mesh meant for 3D printing (STL), not an exact B-rep.

This package must not import CadQuery or Qt, so it can be used headless.
"""

import warp as _wp

# No init banner / kernel-compile logs in the editor console; warnings still show.
_wp.config.log_level = max(_wp.config.log_level, _wp.LOG_WARNING)

from .beams import beam_lattice
from .cells import (
    bcc_heterogeneous_lattice,
    cubic_heterogeneous_lattice,
    cylinder,
    diamond_heterogeneous_lattice,
    fbcc_heterogeneous_lattice,
    fcc_heterogeneous_lattice,
    fcc_martensite,
    rco_heterogeneous_lattice,
    tco_heterogeneous_lattice,
    tcubic_heterogeneous_lattice,
)
from .mesh import Mesh, extract_mesh
from .tpms import (
    gyroid_heterogeneous_lattice,
    gyroid_homogeneous_lattice,
    schwartz_d_heterogeneous_lattice,
    schwartz_p_heterogeneous_lattice,
    transition_layer,
)

__all__ = [
    "Mesh",
    "extract_mesh",
    "beam_lattice",
    "bcc_heterogeneous_lattice",
    "cubic_heterogeneous_lattice",
    "cylinder",
    "diamond_heterogeneous_lattice",
    "fbcc_heterogeneous_lattice",
    "fcc_heterogeneous_lattice",
    "fcc_martensite",
    "rco_heterogeneous_lattice",
    "tco_heterogeneous_lattice",
    "tcubic_heterogeneous_lattice",
    "gyroid_heterogeneous_lattice",
    "gyroid_homogeneous_lattice",
    "schwartz_d_heterogeneous_lattice",
    "schwartz_p_heterogeneous_lattice",
    "transition_layer",
]
