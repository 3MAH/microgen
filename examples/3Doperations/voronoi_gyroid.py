"""
Voronoi gyroid
==============

Cut a gyroid sheet into grains using a weighted Voronoi (Laguerre)
tessellation. Adjacent grains share nodes and triangular faces. Install
``microgen[meshers]`` to run this example.
"""

import numpy as np

from microgen import Rve, Tessellation, Tpms, pack_spheres
from microgen.shape import surface_functions

rve = Rve(center=(0.5, 0.5, 0.5), dim=1, pbc=False)
sizes = np.random.default_rng(42).uniform(0.7, 1.3, 100)
spheres = pack_spheres(rve, sizes, volume_fraction=0.4)
cells = Tessellation.from_spheres(spheres.centers, spheres.radii, rve)

# %%
# Mesh the entire sheet once. The partitioner accepts nonperiodic linear
# tetrahedra. Turn off the default TPMS periodicity on all three axes.

gyroid = Tpms(
    center=rve.center,
    surface_function=surface_functions.gyroid,
    offset=0.2,
)
sheet = gyroid.generate_volume_mesh(
    type_part="sheet", backend="meshers", cells=48, periodic=rve.pbc
)

# %%
# Allow boundary vertices to travel up to 0.01 length units during quality
# improvement. This can change the volume of each grain. Omit the argument
# for an exact subdivision of the original tetrahedra.

grains = cells.partition_mesh(sheet, max_surface_displacement=0.01)
grains.save("voronoi_gyroid.vtu")
print(f"Relative volume change {grains.volume / sheet.volume - 1:.3%}")

# %%
# Each tetrahedron carries its site index. Interface triangles point from
# the first grain in each pair toward the second. Colors distinguish grains.

grain_ids = grains.cell_data["grain_id"]
interfaces = grains.field_data["meshers_interfaces"]
neighbors = grains.field_data["meshers_interface_regions"]

# %%
# .. image:: /_static/examples/Gyroid-voro.png
#    :alt: Conforming triangles on the exterior of a gyroid split into grains.
#
# sphinx_gallery_thumbnail_path = "_static/examples/Gyroid-voro.png"
