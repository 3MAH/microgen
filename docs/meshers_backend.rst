.. _meshers_backend:

Surface and volume meshes with Meshers
======================================

Install the optional Meshers 0.4.1 backend with ``pip install 'microgen[meshers]'``.
Save volume meshes as VTU files to keep periodic node pairs and boundary facets.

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

Sphere packings
~~~~~~~~~~~~~~~

Mesh the spheres themselves with the packing's periodic axes. The two
pieces of the sphere crossing the x boundary have the same ``particle_id``.

.. code-block:: python

   from microgen import Rve, pack_spheres

   box = Rve(center=(2.5, 0.5, 0.5), pbc=(True, False, False))
   packing = pack_spheres(
       box, [0.2, 0.15], initial_centers=[[2.05, 0.5, 0.5], [2.5, 0.5, 0.5]]
   )
   grid = packing.generate_volume_mesh(cells=32)
   skin = packing.generate_surface_mesh(cells=48)

Each cell takes the zero-based sphere ID at its center. The mesh covers
the union of the spheres. Touching particles have no fitted internal
interface. For distance and ID queries, use
``packing.to_meshers_field().nearest(points)``. Beyond the field's search
range, Meshers returns ``meshers.NO_PARTICLE``.

To mesh the pore space, pass ``complement=True``. Start with 24 equal
spheres at random positions and let FIRE relax them in stages to 66%.
Keep those centers and set the final fraction to 60% to open narrow
gaps between the spheres. Both meshes use the same radii.

.. code-block:: python

   import numpy as np
   from microgen import Rve, pack_spheres

   box = Rve(pbc=True)
   sizes = np.ones(24)
   centers = None
   for fraction in (0.56, 0.60, 0.62, 0.64, 0.65, 0.66):
       centers = pack_spheres(
           box, sizes, volume_fraction=fraction, initial_centers=centers, seed=42
       ).centers
   packing = pack_spheres(box, sizes, volume_fraction=0.60, initial_centers=centers)
   options = dict(cells=96, threads=8, max_tetrahedra=12_000_000)
   solid = packing.generate_volume_mesh(**options)
   pores = packing.generate_volume_mesh(complement=True, **options)

.. list-table::
   :header-rows: 1

   * - Spheres (60%)
     - Pore space (40%)
   * - .. image:: /_static/examples/meshers_packing.png
          :alt: Equal spheres colored by particle ID in a periodic cube.
     - .. image:: /_static/examples/meshers_pores.png
          :alt: Blue pore walls with gold cross sections on the periodic faces.

The smallest gap is about 0.0117 box lengths. At 96 cells per axis,
the 24 spheres stay separate and the pore space is connected.
Each mesh matches across opposite box faces. Meshers fits the two
volumes independently, so their interface nodes can differ. The pore
mesh has no ``particle_id``. Use ``generate_surface_mesh(complement=True)``
to extract its closed Tet4 boundary with periodic pairs and face tags.

Direct sphere surfaces use linear edge crossings by default on periodic
boxes. Meshers 0.4.1 can reject analytic crossings when opposite cap
nodes differ. Refine ``cells`` to reduce the volume error on small spheres.

Dense random packing
~~~~~~~~~~~~~~~~~~~~

For a larger sample, grow 128 equal spheres in stages to 63% and
keep their final radii.

.. code-block:: python

   import numpy as np
   from microgen import Rve, pack_spheres

   box = Rve(pbc=True)
   sizes = np.ones(128)
   centers = None
   for fraction in (0.58, 0.60, 0.62, 0.625, 0.63):
       packing = pack_spheres(
           box, sizes, volume_fraction=fraction, initial_centers=centers, seed=42
       )
       centers = packing.centers

.. image:: /_static/examples/packing_equal.png
   :alt: A random periodic packing of 128 equal spheres at 63% solid fraction.
   :width: 65%

The figure shows the sphere geometry before meshing. The attainable
fraction depends on the seed and particle count. A mesh can bridge
narrow gaps even when the total volume is accurate. Check connectivity
before using it for flow or contact analysis.

CAD assemblies
~~~~~~~~~~~~~~

Pass a STEP or IGES path to ``mesh_assembly`` or install
``microgen[cad,meshers]`` to build a compound in memory. Meshers supports
orthogonal solids in a common frame and right prisms with parallel axes.
Use millimetres and cut the inclusions out of the matrix before meshing.

.. code-block:: python

   from microgen import mesh_assembly
   from microgen.cad import make_box, make_compound, make_cylinder

   matrix = make_box((3, 2, 1.2), (0, 0, 0))
   fibers = [
       make_cylinder(0.32, 1.2, (x, y, 0), axis=(0, 0, 1))
       for y in (-0.48, 0.48) for x in (-0.94, 0, 0.94)
   ]
   for fiber in fibers:
       matrix = matrix.cut(fiber)
   grid = mesh_assembly(make_compound([matrix, *fibers]), size=0.16)

.. image:: /_static/examples/meshers_fibers.png
   :alt: Six cylindrical fibers lifted out of the matrix to show the matching triangles.

The fibers are lifted for display. In the mesh, adjacent solids share
nodes. Each tetrahedron carries its ``solid_id``. The field arrays
``meshers_interfaces``, ``meshers_interface_solids`` and
``meshers_interface_tags`` give each shared triangle, its two solids and
the corresponding CAD face tags.

Tagged surfaces
~~~~~~~~~~~~~~~

Use ``microgen.remesh_patches(skin, length=0.1, patches="region")`` on a
nonperiodic triangle surface with integer cell labels. Only the chosen
labels transfer to the new mesh. Set ``feature_angle`` in degrees to keep
sharp edges within a patch. The remesher rejects periodic node pairs
because it cannot synchronize opposite faces.
