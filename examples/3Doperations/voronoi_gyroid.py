"""
Voronoi gyroid
==============

Intersect each cell of a weighted Voronoi (Laguerre) tessellation with a
gyroid sheet, then mesh the resulting phases with gmsh.

Requires the CAD backend: ``pip install microgen[cad]``.
"""

from pathlib import Path

import numpy as np
import pyvista as pv

from microgen import Phase, Rve, Tessellation, Tpms, mesh
from microgen.cad import make_compound
from microgen.shape import surface_functions

directory = Path.cwd() if pv.BUILDING_GALLERY else Path(__file__).parent
sites = np.loadtxt(directory / "sites.txt")
rve = Rve(center=(0.5, 0.5, 0.5), dim=1, pbc=False)
polyhedra = Tessellation.from_spheres(sites[:, :3], sites[:, 3], rve).cells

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
