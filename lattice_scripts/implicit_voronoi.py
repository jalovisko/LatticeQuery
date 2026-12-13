# Voronoi lattice for 3D printing, generated as a mesh (on the GPU if available).
# Requires: pip install -e ".[implicit]" scipy
import numpy as np
from scipy.spatial import Voronoi

from lq.implicit import beam_lattice

# BEGIN USER INPUT

side = 40.  # mm
n_seeds = 300
strut_radius = 0.5
printer_resolution = 0.2  # mm; the mesh is never finer than this

# END USER INPUT

seeds = np.random.default_rng(0).random((n_seeds, 3)) * side
vor = Voronoi(seeds)
edges = set()
for ridge in vor.ridge_vertices:
    for i, j in zip(ridge, ridge[1:] + ridge[:1]):
        # -1 marks a vertex at infinity
        if i >= 0 and j >= 0:
            edges.add((min(i, j), max(i, j)))
struts = vor.vertices[np.array(sorted(edges))]
inside = np.all((struts >= 0) & (struts <= side), axis=(1, 2))

result = beam_lattice(struts[inside], strut_radius,
                      printer_resolution = printer_resolution)
show_object(result, name = 'voronoi')
