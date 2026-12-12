# Gyroid lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import gyroid_heterogeneous_lattice

# BEGIN USER INPUT

unit_cell_size = 20.
min_thickness = 1.
max_thickness = 2.
Nx = 2
Ny = 2
Nz = 2
voxel_size = 0.4  # smaller = finer surface, but larger mesh

# END USER INPUT

gyroid = gyroid_heterogeneous_lattice(unit_cell_size,
                                      min_thickness,
                                      max_thickness,
                                      Nx, Ny, Nz,
                                      direction = 'z',
                                      voxel_size = voxel_size)
show_object(gyroid, name = 'gyroid')
