"""
Voronoi gyroid
==============

Intersect each cell of a weighted Voronoi (Laguerre) tessellation with a
gyroid sheet, then mesh the resulting phases with gmsh.

Requires the CAD backend: ``pip install microgen[cad]``.
"""

import numpy as np

from microgen import Phase, Rve, Tessellation, Tpms, mesh, pack_spheres
from microgen.cad import make_compound
from microgen.shape import surface_functions

rve = Rve(center=(0.5, 0.5, 0.5), dim=1, pbc=False)
sizes = np.random.default_rng(42).uniform(0.7, 1.3, 100)
spheres = pack_spheres(rve, sizes, volume_fraction=0.4)
polyhedra = Tessellation.from_spheres(spheres.centers, spheres.radii, rve).cells

gyroid = Tpms(
    center=(0.5, 0.5, 0.5),
    surface_function=surface_functions.gyroid,
    offset=0.2,
)
gyroid = gyroid.generate_cad(type_part="sheet")

phases = []
for polyhedron in polyhedra:
    shape = polyhedron.generate_cad()
    phases.append(Phase.from_cad(shape.intersect(gyroid)))

compound = make_compound([phase.cad for phase in phases])
step_file = "voronoi_gyroid.step"
compound.export_step(step_file)

vtk_file = "voronoi_gyroid.vtk"
mesh(
    mesh_file=step_file,
    list_phases=phases,
    size=0.05,
    order=1,
    output_file=vtk_file,
)

# %%
# .. image:: /_static/examples/Gyroid-voro.png
#
# sphinx_gallery_thumbnail_path = "_static/examples/Gyroid-voro.png"
