"""
Graded Laguerre foam
====================

Pores grow from left to right along x. The two ends are bounded so the
fine and coarse regions stay separate. Across y and z the block repeats,
with each cut strut continuing on the opposite face.

.. image:: /_static/examples/graded_foam.png
   :alt: Graded foam with open sides that repeat across the width and height.

Start with a particle size distribution (PSD) by number. FIRE separates
the spheres. Each sphere then owns the points where squared distance to
its center minus squared radius is smallest. Thicken the edges shared by
these Laguerre cells to make the foam.

.. image:: /_static/examples/foam_stages.png
   :alt: The same graded block as packed spheres, Laguerre cells and struts.

Purple marks the smallest spheres and yellow the largest. Each cell has
the color of its sphere. Spheres and cells that cross a periodic face
reappear on the opposite side. The rendering separates the cells slightly
to show their faces. In the model they fill the entire box.

The sphere packing occupies 43% of the box. At a strut diameter of
0.038, the foam occupies about 12.4%. Cutting the mesh into three equal
lengths gives solid fractions of 20.1%, 10.3% and 6.9% from left to right
at a resolution of 720 intervals along x.
"""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pyvista as pv

from microgen import Rve, Tessellation, pack_spheres

DEFAULT_PERIODIC = "yz"

# %%
# A uniform PSD spans 1 ± spread. For a lognormal PSD, spread is the
# standard deviation of log radius. Set it to zero for equal spheres.
# Replace sizes with measured radii to use a custom distribution.
# The fraction scales all radii together and keeps their ratios.


def graded_foam(
    count=216,
    psd="uniform",
    spread=0.55,
    fraction=0.43,
    seed=0,
    periodic=DEFAULT_PERIODIC,
    grade="x",
    thickness=0.038,
    blend=0.032,
):
    """Build the packing and foam so either can be inspected or exported."""
    if psd not in ("uniform", "lognormal") or spread < 0:
        raise ValueError("Choose uniform or lognormal and a nonnegative spread")
    if psd == "uniform" and spread >= 1:
        raise ValueError("Uniform spread must be less than one")
    # Keep the size sample fixed when changing the packing seed.
    rng = np.random.default_rng(42)
    if psd == "uniform":
        sizes = rng.uniform(1 - spread, 1 + spread, count)
    else:
        sizes = rng.lognormal(0, spread, count)

    if periodic != "none" and not set(periodic) <= set("xyz"):
        raise ValueError("Use none or a combination of x, y and z for periodic")
    box = Rve(dim=(3, 1, 1), pbc=tuple(axis in periodic for axis in "xyz"))
    if grade not in ("none", "x", "y", "z"):
        raise ValueError("Choose none, x, y or z for grade")
    axis = None if grade == "none" else "xyz".index(grade)
    spheres = pack_spheres(
        box,
        sizes,
        volume_fraction=fraction,
        grading_axis=axis,
        seed=seed,
    )
    cells = Tessellation.from_spheres(spheres.centers, spheres.radii, box)
    return spheres, cells.open_cell_foam(strut_radius=thickness / 2, blend=blend)


# %%
# The default ``periodic="yz"`` applies to both the packing and the
# Laguerre cells. Only the two x ends have struts along the wall edges.
# Use ``periodic="none"`` for a block bounded on all six faces.
# With ``periodic="xyz"`` the smallest spheres start at both ends and the
# largest in the middle. FIRE can move spheres across the initial layers.
#
# The packing fraction measures the spheres. The foam's relative density
# is the solid volume of the struts divided by the box volume. Increase
# thickness to raise it or increase count to make smaller pores. Check
# the density at a finer resolution before using it for design.
#
# Keeping the packing fixed and increasing the diameter from 0.038 to
# 0.055 raises the measured solid fraction from 12.4% to 20.8% at 540
# intervals along x. Short struts can merge as they thicken.
#
# .. image:: /_static/examples/foam_thicker.png
#    :alt: Thicker struts close some of the windows at the fine end.
#
# With the original diameter and all three axes periodic, the pore sizes
# rise toward the middle and fall again. Struts crossing a face continue
# on the opposite face.
#
# .. image:: /_static/examples/foam_periodic.png
#    :alt: Fully periodic foam with small pores at both ends.
#
# The following preview uses a coarser grid to keep the gallery responsive.
if pv.BUILDING_GALLERY:
    spheres, foam = graded_foam()
    surface = foam.generate_surface_mesh(resolution=360)
    print(f"Foam relative density {surface.volume / np.prod(spheres.rve.dim):.1%}")
    surface.plot(color="#a6bac9", smooth_shading=True)


# %%
# Meshing the graded block
# ------------------------
#
# With a Meshers wheel that provides ``StrutField``, use the same foam for
# a tetrahedral mesh. The two x ends stay bounded. The nodes and faces
# match across y and z.
#
# .. code-block:: python
#
#     spheres, foam = graded_foam()
#     grid = foam.generate_volume_mesh(
#         backend="meshers", cells=(128, 64, 64), threads=8
#     )
#     pairs_y = grid.field_data["periodic_pairs_y"]
#     pairs_z = grid.field_data["periodic_pairs_z"]
#
# At this diameter, 48 intervals along y and z failed the default
# geometry check. Increasing both to 64 kept the same tolerance.
# Changing the packing or the thickness can change the resolution needed.
# The check samples the mesh. It can miss small features on the original
# surface, so compare against a finer reference before using the result.
#
# .. image:: /_static/examples/graded_meshers.png
#    :alt: Surface triangles on the graded block, with smaller pores at left.
#
# Run the script with ``--help`` for the export controls. For example, try
# ``--psd lognormal --spread 0.22 --periodic yz --thickness 0.045``.
# Use ``--grade none`` to compare against an ungraded packing.
if __name__ == "__main__" and not pv.BUILDING_GALLERY:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=216)
    parser.add_argument("--seed", type=int, default=0, help="FIRE initialization seed")
    parser.add_argument("--psd", choices=("uniform", "lognormal"), default="uniform")
    parser.add_argument("--spread", type=float, default=0.55)
    parser.add_argument("--fraction", type=float, default=0.43)
    parser.add_argument(
        "--periodic",
        default=DEFAULT_PERIODIC,
        help="Periodic axes (default: %(default)s). Use none for hard walls.",
    )
    parser.add_argument("--grade", choices=("none", "x", "y", "z"), default="x")
    parser.add_argument("--thickness", type=float, default=0.038, help="Strut diameter")
    parser.add_argument("--blend", type=float, default=0.032)
    parser.add_argument("--resolution", type=int, default=540)
    parser.add_argument("--output", type=Path, default=Path("graded_foam.stl"))
    options = vars(parser.parse_args())
    output = options.pop("output")
    resolution = options.pop("resolution")
    spheres, foam = graded_foam(**options)
    surface = foam.generate_surface_mesh(resolution=resolution)
    surface.save(output)
    print(f"Sphere packing fraction {spheres.volume_fraction:.2%}")
    print(f"Foam relative density {surface.volume / np.prod(spheres.rve.dim):.2%}")

# sphinx_gallery_thumbnail_path = "_static/examples/graded_foam.png"
