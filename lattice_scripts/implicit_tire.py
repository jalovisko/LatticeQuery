# Conformal cylindrical (tire) lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]"
from lq.implicit import cylinder

# BEGIN USER INPUT

z_uc = 8 # no. of Z unit cells
angle_uc_size = 15 # degrees
z_uz_size = 100 # mm
r_uz_size = 100 # mm
min_thickness = 10 # strut radius, mm
max_thickness = 40 # strut radius, mm
inner_radius = 350 # mm
outer_radius = 950 # mm
printer_resolution = 5.0  # mm; the mesh is never finer than this

# END USER INPUT

result = cylinder(
    z_uc, angle_uc_size, z_uz_size, r_uz_size,
    min_thickness, max_thickness,
    inner_radius, outer_radius,
    printer_resolution = printer_resolution)
show_object(result, name = 'tire')
