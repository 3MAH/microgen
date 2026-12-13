.. _meshers_backend:

Volume meshes with Meshers
==========================

Install the optional Meshers 0.4 backend with ``pip install 'microgen[meshers]'``.
These examples export tetrahedral volume meshes as VTU files, retaining
periodic node pairs and boundary facets.

Microgen requests one worker by default. Pass ``threads=None`` to let
Meshers choose the worker count for native and compiled fields. NumPy
callbacks and retained intersections still run serially. Mapped and clipped
domains require one worker.

The VTU file keeps the diagnostics reported by the backend in
``grid.field_data``. Look for ``meshers_threads``, ``meshers_evaluator``
and ``meshers_defeaturing_moves``. The last counts surface moves during
quality correction. Meshers checks distances at samples. Compare small
features with a finer reference when geometry accuracy matters.

For a ``Tpms`` with a constant offset, the mesh is periodic on the three axes
by default, and ``geometry_tolerance`` is relative to the smallest
``cell_size`` (pass ``geometry_tolerance_mode="absolute"`` for a tolerance in
length units). With ``density``, the offset is fitted on the VTK grid, so the
meshed volume fraction can differ from ``density`` by about 1 %; a larger
``algo_resolution`` reduces the gap.

The uniform Gyroid unit cell is periodic along all three axes:

.. literalinclude:: ../examples/TPMS/meshers/gyroid.py
   :language: python

A pointwise callable can grade the thickness offset. This example varies
the offset along z, so only x and y remain periodic. A linear offset does
not imply a linear density gradient. The callable must use operations
supported by the Meshers expression compiler to use compiled evaluation.

.. literalinclude:: ../examples/TPMS/meshers/graded_gyroid.py
   :language: python

Sampled and mapped TPMS
~~~~~~~~~~~~~~~~~~~~~~~

The extended backend also accepts offset arrays and ``OffsetGrading`` objects.
Their values are frozen on the original grid, including any normalization.
Tensor grids use trilinear interpolation with linear extrapolation. Clipped
grids use simplex interpolation with nearest-sample extension outside the
sample hull. These paths use NumPy callbacks. ``grading.as_field(grid)``
requires an explicit reference grid for the same reason.

Cylindrical and spherical patches use their original parameter fields and
coordinate maps. Full angular turns are welded at the seam; sector periodicity
exports a rigid ``periodic_transform_*`` matrix instead of a constant shift.
Parameter coordinates and named constraint masks are retained in the VTU file.
Mapped intersections require Tet4 and one thread. On mapped and clipped domains,
Meshers takes ``geometry_tolerance`` in absolute length units by default.
Straight nonperiodic sweeps can adapt their named physical constraints.
Spherical domains containing poles or the origin and cylindrical domains
touching their axis are rejected.

``Infill`` and ``GradedInfill`` retain the input object's signed-distance
envelope, which must be closed and manifold. Swept annuli require
``0 < radial_min < radial_max`` and an open regular curve. The forward and
inverse curve maps use the same interpolated frames. Straight Tet4 sweeps use
named-seed adaptation when its options are supported; curved sweeps and other
adaptive options use the Cartesian field route, without mapped periodic ends.
Closed curves and collapsed axes remain unsupported. Quality failures propagate
without changing the requested threshold or falling back to VTK/MMG.

The annular Gyroid regressions cover cell counts ``(16, 8, 48)`` and
``(24, 12, 64)`` with four optimization passes, and scalar ``16`` with one
pass. They check positive tetrahedra, minimum quality 0.1, volume within 1%,
closed surfaces, named constraints and a 250,000-node/tetrahedron limit.
These qualified cases do not establish readiness for arbitrary sweep curves.

.. literalinclude:: ../examples/TPMS/meshers/extended_tpms.py
   :language: python

Periodic foams
~~~~~~~~~~~~~~

.. code-block:: python

   from microgen import VoronoiFoam

   foam = VoronoiFoam(
       cell_counts=(2, 2, 2), strut_radius=0.065, blend=0.05,
       jitter=0.75, seed=42, periodic=True,
   )
   grid = foam.generate_volume_mesh(backend="meshers", cells=40)
   pairs = grid.field_data["periodic_pairs_x"]

Each row of ``pairs`` links matching nodes on opposite x faces. For boundary
triangles alone, use ``foam.generate_surface_mesh(backend="meshers", cells=40)``.
The pairs then index the surface points.

.. image:: /_static/examples/foam_meshers.png
   :alt: Boundary triangles on a periodic foam with cut struts.

The :ref:`graded foam <sphx_glr_examples_Lattices_graded_foam.py>` repeats
along y and z. For its default strut diameter, use ``cells=(128, 64, 64)``
to resolve the struts across the shorter sides.

.. image:: /_static/examples/graded_meshers.png
   :alt: Mesh of a graded foam with smaller pores at the left end.

Tapered struts and direct surfaces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Vary the radius independently of the pore layout. Microgen samples a
callable at each endpoint in local box coordinates, wraps periodic images
and interpolates the radius along the strut. You can also supply two radii
per edge in the order of ``tessellation.edges``.

.. code-block:: python

   from microgen import VoronoiFoam

   foam = VoronoiFoam(
       dim=(2, 1, 1), cell_counts=(5, 3, 3), jitter=0.6, seed=8,
       periodic=(False, True, True), blend=0.035,
       strut_radius=lambda x, y, z: 0.052 + 0.025 * x,
   )
   surface = foam.generate_surface_mesh(
       backend="meshers", direct=True, linear=True, cells=(192, 96, 96)
   )

.. image:: /_static/examples/graded_direct.png
   :alt: Struts thicken from left to right with the pore layout held fixed.

``direct=True`` skips tetrahedralization. Leave it off when the triangles
must match a volume mesh. For this foam, ``linear=True`` avoids an inverted
triangle at an analytic edge intersection. The finer grid resolves the
surface at the default tolerance. For a reverse distance check, pass wall
samples in world coordinates as ``reference_points``.

Periodic grains
~~~~~~~~~~~~~~~

Use the same periodic axes for the packing and the Tet4 mesh. Grain IDs
follow the sites across the box faces. The mesh must span the full RVE
along each periodic axis. Rotated boxes and mapped meshes are unsupported.

.. code-block:: python

   import numpy as np
   from microgen import Rve, Tessellation, Tpms, pack_spheres
   from microgen.shape.surface_functions import gyroid

   box = Rve(center=(0.5, 0.5, 0.5), pbc=True)
   sizes = np.random.default_rng(42).uniform(0.7, 1.3, 12)
   spheres = pack_spheres(box, sizes, volume_fraction=0.4)
   cells = Tessellation.from_spheres(spheres.centers, spheres.radii, box)
   sheet = Tpms(gyroid, center=box.center, offset=0.5).generate_volume_mesh(
       type_part="sheet", backend="meshers", cells=24, periodic=box.pbc
   )
   grains = cells.partition_mesh(
       sheet, quality_target=0.2, require_target=False, max_surface_displacement=0.01
   )
   print(grains.field_data["meshers_below_threshold"])

.. image:: /_static/examples/periodic_grains.png
   :alt: Two copies of the gyroid with matching grain colors across the join.

Omit the quality and displacement options for exact subdivision. With a
quality target, Meshers raises an error if any mean ratio falls short.
The example accepts a best-effort result so you can inspect the count,
``meshers_minimum_mean_ratio`` and ``meshers_grain_volumes``. Allowing
surface motion can change the total volume and individual grain volumes.
