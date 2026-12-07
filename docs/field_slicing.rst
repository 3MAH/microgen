Implicit geometry for printing
==============================

Microgen can evaluate a bounded field on an XY plane. The result can be a
pixel mask for a projection printer or a set of closed contours for a
scan planner. Neither operation constructs a surface mesh.

The examples use a six-millimetre gyroid cell with a 0.6 mm sheet thickness.
Its lower corner is at the origin. Use ``as_sheet()`` to select the solid
wall around the gyroid's mid-surface.

.. code-block:: python

   import numpy as np
   from microgen import Phase, Tpms, surface_functions
   from microgen.slicing import slice_contours, slice_mask, write_cli

   gyroid = Tpms(surface_function=surface_functions.gyroid,
                 cell_size=6, offset=0.6, center=(3, 3, 3))
   solid = Phase.from_shape(gyroid.as_sheet())
   rings = slice_contours(solid, z=2.5, pitch=0.05)
   write_cli(solid, "gyroid.cli", pitch=0.05, layer_height=0.1, mm_per_unit=1)

The ASCII Common Layer Interface file holds closed XY polylines. Each layer
records its upper Z coordinate and represents the section sampled halfway
through its thickness. The empty first record sets the bottom Z coordinate.
Exterior rings run counterclockwise and holes run clockwise. Choose an XY
pitch and layer height that resolve the smallest wall and gap in the build
orientation. Set ``mm_per_unit=1000`` for a phase expressed in metres.

Evaluating layers on demand
---------------------------

A controller or a companion computer can hold the field in memory and request
one layer at a time. For a raster device, supply the pixel centres in the same
physical coordinate system as the phase. The order of ``y`` sets the row
direction. This example samples a 6 mm square at 50 micrometres per pixel.

.. code-block:: python

   centres = (np.arange(120) + 0.5) * 0.05
   mask = slice_mask(solid, x=centres, y=centres[::-1], z=2.5)
   # mask[row, column] is True for a pixel whose centre is inside the solid.

An application can request a mask at each exposure height without creating
a slice file. Integrating a printer requires an interface that accepts masks
or paths, a calibrated mapping between model and machine coordinates, and a
way to signal when the next layer is ready. The controller handles exposure
and motion. For a scanning laser or extrusion machine, the contours still
need a process-specific path planner.

Exchanging the gyroid equation
------------------------------

Install the optional ``lib3mf`` Python package (tested with 2.5) to write the
same sheet as a 3MF implicit function graph. A reader that supports the 3MF
Volumetric and Implicit extensions can evaluate it at its own resolution.
The only triangles in this file define the bounding box required by 3MF.

.. code-block:: python

   from microgen.implicit_3mf import write_gyroid_3mf

   write_gyroid_3mf(gyroid, "gyroid.3mf", unit="millimeter")

The exporter supports the built-in Cartesian gyroid with constant sheet
thickness, including its cell sizes, repetitions, phase shift and pose.
Direct layer sampling also works with other callable fields, imported
nTop bodies and sampled volumes.

Dense volume exchange
---------------------

Use VTK ImageData to exchange a sampled scalar field with ParaView.
Microgen stores point samples and the phase isovalue in the VTI file.
On import it interpolates the samples in physical coordinates. For an
external image, select the scalar array and isovalue explicitly.

.. code-block:: python

   from microgen.volume_io import read_vti, write_vti

   write_vti(solid, "gyroid.vti", dimensions=(81, 81, 81))
   restored = read_vti("gyroid.vti")

For NRRD or its detached-header variant NHDR, install ``pynrrd``. Select a
single label from a segmentation or an isovalue from a scalar image.
Coordinates follow the header's origin and axis directions, in its native
coordinate frame and units. Axis spacings alone define an axis-aligned image.
The sampling domain spans the first and last sample centres on each axis.

.. code-block:: python

   from microgen.volume_io import read_nrrd

   grains = read_nrrd("segmentation.nhdr", label=3)
   material = read_nrrd("scan.nrrd", iso=800, inside_above=True)
