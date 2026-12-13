"""
Periodic foams from packed spheres
=================================

Compare jittered seeds with a packing of 96 spheres. For ordinary Voronoi
cells the nearest center wins. For Laguerre cells the smallest squared
distance minus squared radius wins. This moves the boundary between two
touching spheres to their contact point.

Run with ``--output`` and a directory to save three STL meshes and the
sphere coordinates and radii. Use ``--repeat 5`` for a warm-up followed by
five interleaved timings.
"""

from argparse import ArgumentParser
from pathlib import Path
from time import perf_counter

import numpy as np
import pyvista as pv

from microgen import Rve, Tessellation, pack_spheres

BOX = Rve(dim=(2, 1, 1), pbc=(True, True, True))
COUNTS = (6, 4, 4)
SEED = 42
RADIUS = 0.020
BLEND = 0.032
RESOLUTION = 288
METHODS = ("Jittered", "Voronoi", "Laguerre")

# %%
# FIRE relaxes sphere overlaps. The target packing fraction scales all
# radii once. Omit it to preserve absolute radii. A packing that cannot
# settle within the step budget raises an error.


def packing():
    """Relax one polydisperse packing shared by both packing-based cases."""
    sizes = np.random.default_rng(SEED).uniform(0.65, 1.35, np.prod(COUNTS))
    return pack_spheres(BOX, sizes, seed=5, volume_fraction=0.52)


def diagram(method, spheres):
    """Use one seed per subdivision or the centers of the same spheres."""
    if method == "Jittered":
        index = np.indices(COUNTS).reshape(3, -1).T
        offset = np.random.default_rng(SEED).uniform(-0.5, 0.5, index.shape)
        sites = (index + 0.5 + 0.75 * offset) / COUNTS * BOX.dim + BOX.min_point
        return Tessellation(sites, BOX)
    if method == "Voronoi":
        return Tessellation(spheres.centers, BOX)
    if method == "Laguerre":
        return Tessellation.from_spheres(spheres.centers, spheres.radii, BOX)
    raise ValueError(f"Unknown method {method}")


# %%
# Use the same packing for both tessellations. The open-cell foam follows
# the cell edges. Its porosity depends on strut radius and junction blend,
# even when the packing fraction stays fixed.
if pv.BUILDING_GALLERY:
    spheres = packing()
    cells = diagram("Laguerre", spheres)
    foam = cells.open_cell_foam(strut_radius=RADIUS, blend=BLEND)
    surface = foam.generate_surface_mesh(resolution=RESOLUTION)
    surface.plot(color="#a6bac9", smooth_shading=True)


# %%
# Measure construction and meshing separately. Sphere packing is shared
# between the two methods that use it.
def compare(repeat=1, output=None, progress=None):
    """Time each stage separately. Exclude file I/O and volume measurements."""
    if repeat < 1:
        raise ValueError("repeat must be positive")
    timings = {name: [] for name in METHODS}
    packing_times = []
    results = {}
    if output is not None:
        output.mkdir(exist_ok=True, parents=True)
    for run in range(-int(repeat > 1), repeat):
        start = perf_counter()
        spheres = packing()
        packed = perf_counter()
        if run >= 0:
            packing_times.append(1000 * (packed - start))
        for i in range(len(METHODS)):
            name = METHODS[(i + run) % len(METHODS)]
            if progress:
                progress(run, i, name)
            start = perf_counter()
            cells = diagram(name, spheres)
            foam = cells.open_cell_foam(RADIUS, blend=BLEND)
            built = perf_counter()
            mesh = foam.generate_surface_mesh(resolution=RESOLUTION)
            meshed = perf_counter()
            if run >= 0:
                timings[name].append([1000 * (built - start), 1000 * (meshed - built)])
            if run == repeat - 1:
                if output is not None:
                    mesh.save(output / f"{name}.stl")
                results[name] = {
                    "timings_ms": timings[name],
                    "porosity": float(1 - mesh.volume / np.prod(BOX.dim)),
                    "triangles": mesh.n_cells,
                    "edges": len(cells.edges),
                    "cell_volume_cv": float(
                        cells.cell_volumes.std() / cells.cell_volumes.mean()
                    ),
                }
    if output is not None:
        np.savetxt(
            output / "spheres.csv",
            np.column_stack((spheres.centers, spheres.radii)),
            header="x,y,z,radius",
            comments="",
            delimiter=",",
        )
    return {"packing_ms": packing_times, "methods": results}


if __name__ == "__main__" and not pv.BUILDING_GALLERY:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = compare(args.repeat, args.output)
    print(f"Shared FIRE packing {np.median(report['packing_ms']):.1f} ms")
    for method, result in report["methods"].items():
        cells_ms, mesh_ms = np.median(result["timings_ms"], axis=0)
        print(
            f"{method}   cells + edges {cells_ms:.1f} ms   mesh {mesh_ms:.1f} ms   "
            f"porosity {result['porosity']:.2%}"
        )

# %%
# Tetrahedra and matching boundary triangles
# ------------------------------------------
#
# With Meshers installed, start with a small periodic box. The volume mesh
# stores its exterior triangles in ``grid.field_data["meshers_boundary_faces"]``.
# To get just the surface, call ``generate_surface_mesh`` instead. It runs the
# same tetrahedral mesher and renumbers the boundary nodes.
#
# .. code-block:: python
#
#     from microgen import VoronoiFoam
#
#     foam = VoronoiFoam(
#         cell_counts=(2, 2, 2), strut_radius=0.065, blend=0.05,
#         jitter=0.75, seed=42, periodic=True,
#     )
#     grid = foam.generate_volume_mesh(backend="meshers", cells=40)
#     surface = foam.generate_surface_mesh(backend="meshers", cells=40)
#     pairs = surface.field_data["periodic_pairs_x"]
#     tags = surface.cell_data["meshers_boundary_tags"]
#
# .. image:: /_static/examples/foam_meshers.png
#    :alt: Boundary triangles of the periodic foam, including cut struts.
#
# The flat sections are the cuts through struts at the box faces. Each
# triangle there has a translated copy on the opposite face.
#
# For a graded block, the foam inherits the periodic axes of its tessellation.
# Choose enough cells to resolve the smallest struts. Even with ``adapt=True``,
# a coarse starting grid can miss features or fail the geometry check.
# Meshers 0.4 evaluates the struts and their gradients directly in Rust.
# Check ``grid.field_data["meshers_defeaturing_moves"]`` to see how many
# surface moves were needed during quality correction.
