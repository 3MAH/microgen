.. _RST QuickStart:

Quick-Start Guide
=================

This guide will help you get started with Microgen quickly. We'll cover the basics of creating shapes, TPMS structures, and exporting your results.

.. jupyter-execute::
   :hide-code:

   import pyvista
   pyvista.set_jupyter_backend('static')
   pyvista.global_theme.background = 'white'
   pyvista.global_theme.window_size = [600, 400]
   pyvista.global_theme.axes.show = False
   pyvista.global_theme.smooth_shading = True
   pyvista.global_theme.split_sharp_edges = True


First Steps
-----------

Import microgen:

.. jupyter-execute::

   import microgen


Creating a Basic TPMS Shape
---------------------------

Let's create a Gyroid TPMS structure, one of the most common triply periodic minimal surfaces:

.. jupyter-execute::

   gyroid = microgen.Tpms(
       surface_function=microgen.surface_functions.gyroid,
       offset=0.3,
       cell_size=1.0,
       repeat_cell=2,
       resolution=20
   )

   # Get the sheet geometry as a PyVista mesh
   sheet = gyroid.sheet
   sheet.plot(color='white')


TPMS Part Types
---------------

Each TPMS can generate different part types:

.. jupyter-execute::

   tpms = microgen.Tpms(
       surface_function=microgen.surface_functions.gyroid,
       offset=0.5,
       resolution=20
   )

   # Sheet (wall) geometry
   sheet = tpms.sheet

   # Upper skeletal (network) geometry
   upper_skeletal = tpms.upper_skeletal

   # Lower skeletal (complementary network) geometry
   lower_skeletal = tpms.lower_skeletal

   sheet.plot(color='lightblue')


Creating Basic Shapes
---------------------

Microgen provides several basic geometric shapes:

.. jupyter-execute::

   # Create a sphere
   sphere = microgen.Sphere(center=(0, 0, 0), radius=0.5)
   sphere_vtk = sphere.generate_surface_mesh()
   sphere_vtk.plot(color='white')

.. jupyter-execute::

   # Create a box
   box = microgen.Box(center=(0, 0, 0), dim=(1, 0.5, 0.3))
   box_vtk = box.generate_surface_mesh()
   box_vtk.plot(color='white')

.. jupyter-execute::

   # Create a cylinder
   cylinder = microgen.Cylinder(center=(0, 0, 0), height=1.0, radius=0.3)
   cylinder_vtk = cylinder.generate_surface_mesh()
   cylinder_vtk.plot(color='white')


Generating CAD Geometry
-----------------------

To create CAD-compatible solids (for 3D printing or CAD software):

.. code-block:: python

   # Generate the OCCT CAD shape (requires the [cad] extra)
   cad_shape = gyroid.generate_cad(type_part='sheet')


Exporting Results
-----------------

Export to STL (from PyVista mesh):

.. code-block:: python

   sheet.save('gyroid_sheet.stl')

Export to STEP (from OCCT ``CadShape``):

.. code-block:: python

   cad_shape = gyroid.generate_cad(type_part='sheet')
   cad_shape.export_step('gyroid_sheet.step')

Export to VTK:

.. code-block:: python

   sheet.save('gyroid_sheet.vtk')


Implicit geometry files
-----------------------

Use the conda-forge ``openvdb`` Python bindings for OpenVDB files.
For NanoVDB, install both ``openvdb`` and ``nanovdb`` in the same environment.
Both formats work on the CPU.

.. code-block:: python

   from microgen import Phase
   from microgen.field_io import read_vdb, write_vdb

   phase = Phase.from_shape(gyroid, resolution=80)
   write_vdb(phase, "gyroid.nvdb", voxel_size=0.02)
   restored = read_vdb("gyroid.nvdb")

Use the ``.vdb`` suffix to write OpenVDB. The phase resolution controls how
finely Microgen samples the source field. The voxel size controls the spacing
of the output grid, in the same length units. Choose both to resolve the
thinnest wall or gap. The file stores float32 signed distances up to three
voxels from the surface, then a constant interior or exterior value.

For a file containing several grids, pass ``grid_name`` to select one.
For density grids, also pass a threshold, for example
``read_vdb("density.vdb", grid_name="density", iso=0.5)``. With a zero
background, densities above 0.5 are inside.

To read a native nTop body, install the
`nTop Core Python package <https://docs.ntop.com/Product-Documentation/ntop-core/python-package>`_
and its native library. Coordinates, bounds and field values are in metres.

.. code-block:: python

   from microgen.field_io import read_implicit

   body = read_implicit("part.implicit")
   value_at_origin = body.field(0, 0, 0)

Next Steps
----------

- See :doc:`field_slicing` for direct layer sampling, CLI slices, volumetric 3MF and dense image exchange.
- Explore the :ref:`basic shape examples <examples_basic_shapes>`
- Check the :ref:`TPMS examples <examples_tpms>` for all available surfaces and gradings
- Learn about :ref:`3D operations <examples_3d_operations>` for repeating and rastering
- See the :ref:`meshing examples <examples_mesh>`
