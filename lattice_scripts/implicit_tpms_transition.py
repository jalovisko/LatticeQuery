# Gyroid to Schwartz P transition lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import transition_layer

# BEGIN USER INPUT

min_thickness = 1.
max_thickness = 2.
unit_cell_size = 20.
size_1 = 2
size_2 = 2
printer_resolution = 0.2  # mm; the mesh is never finer than this

# END USER INPUT

result = transition_layer(
    min_thickness, max_thickness, unit_cell_size,
    size_1, size_2,
    direction = 'Z+',
    printer_resolution = printer_resolution)
show_object(result, name = 'tpms_transition')
