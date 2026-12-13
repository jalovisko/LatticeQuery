# Truncated cubic lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import tcubic_heterogeneous_lattice

# BEGIN USER INPUT

unit_cell_size = 10.
min_strut_diameter = 1.
max_strut_diameter = 2.
min_node_diameter = 1.2
max_node_diameter = 2.4
Nx = 3
Ny = 3
Nz = 5
min_truncation = 0.2
max_truncation = 0.8
printer_resolution = 0.2  # mm; the mesh is never finer than this

# END USER INPUT

result = tcubic_heterogeneous_lattice(
    unit_cell_size,
    min_strut_diameter, max_strut_diameter,
    min_node_diameter, max_node_diameter,
    Nx, Ny, Nz,
    min_truncation, max_truncation,
    direction = 'Z',
    printer_resolution = printer_resolution)
show_object(result, name = 'tcubic')
