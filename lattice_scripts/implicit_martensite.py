# FCC martensite lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import fcc_martensite

# BEGIN USER INPUT

unit_cell_size = 10.
strut_diameter = 1.
node_diameter = 1.2
Ny = 3
Nz = 5
uc_break = 2
printer_resolution = 0.2  # mm; the mesh is never finer than this

# END USER INPUT

result = fcc_martensite(
    unit_cell_size, strut_diameter, node_diameter,
    Ny, Nz, uc_break,
    printer_resolution = printer_resolution)
show_object(result, name = 'martensite')
