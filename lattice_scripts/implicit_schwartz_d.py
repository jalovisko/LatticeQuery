# Schwartz D lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import schwartz_d_heterogeneous_lattice

# BEGIN USER INPUT

unit_cell_size = 20.
min_thickness = 1.
max_thickness = 2.
Nx = 2
Ny = 2
Nz = 3
printer_resolution = 0.2  # mm; the mesh is never finer than this

# END USER INPUT

result = schwartz_d_heterogeneous_lattice(
    unit_cell_size, min_thickness, max_thickness,
    Nx, Ny, Nz,
    rule = 'linear',  # or 'sin', 'parabola'
    printer_resolution = printer_resolution)
show_object(result, name = 'schwartz_d')
