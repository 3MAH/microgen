# Topic notes beyond a single shape

## TPMS design relations
- Offset ↔ volume fraction is monotone on `offset_lim` for each part; the sheet fraction at
  small offset is `≈ offset · |∇F|⁻¹-weighted area / cell volume`, so thin sheets are cheap
  to hit by root finding; skeletal fractions are `1/2` at `offset = 0` by symmetry of the
  nodal functions (gyroid, P, D). Graded offsets (`OffsetGrading`, callable `offset`) make the
  fraction position-dependent: the `density` solver then controls only the mean.
- Nodal approximations are not minimal surfaces: mean curvature is small but non-zero, and
  the sheet is not an exact constant-thickness offset of `F = 0` (thickness `≈ offset/|∇F|`).
  For a true constant thickness, normalize to an SDF first (`normalize_to_sdf`).
- Cylindrical/spherical TPMS need an integer number of angular cells; `repeat_cell` and
  `cell_size` per axis then have different meanings (angular cell = `2π / n`).
- Marching cubes on a periodic cell: place the grid so that the box faces are grid planes
  (`resolution + 1` points including both ends), otherwise face nodes are interpolated and
  the surface is not periodic to `1e-8`.

## Spinodoids and Gaussian random fields
- Cahn's spinodal decomposition solution is a GRF with a spherical-shell spectrum: the
  dominant wavelength is `2π / k0`; anisotropy (Kumar et al. 2020) uses cone/shell filters
  on the wavevector direction, microgen's axis stretch `(a_x, a_y, a_z)` is the ellipsoidal
  shell variant. State which one a paper uses before comparing statistics.
- A GRF with zero mean and unit variance has solid fraction `Φ(-offset)` (standard normal
  CDF) for the set `f ≥ offset`; with a finite number of modes the marginal is only
  approximately Gaussian, hence the Monte Carlo inversion in `compute_threshold_for_porosity`.
- Percolation: below `≈ 0.3` volume fraction the solid phase of an isotropic GRF may
  disconnect; check `Phase.pieces` (26-connectivity) and report the number of bodies.
- Two spinodoids with the same `seed`, `k0`, `bandwidth`, `resolution` and `cell_size` are
  identical; changing `resolution` changes the FFT grid and therefore the realization.

## Lattices and Voronoi
- Strut lattice density in the unit cube: `ρ ≈ Σ π r² ℓ_i / L³` minus joint overlaps; the
  root solve on `strut_radius` uses the CAD or implicit volume, not this estimate.
- Periodic strut lattices: struts crossing the cell boundary are wrapped by
  `periodic_split_and_translate` on the CAD path, or by `implicit_ops.repeat` on the field
  path (equivariant, exact).
- Voronoi cells are convex: the half-space SDF is exact inside each cell and
  `Phase.pieces` on 6-connectivity fragments them at sharp vertices, hence the
  26-connectivity choice.

## Periodic surface and volume meshing (measured 2026-09-14, see memory)
- Frozen periodic surface route (no CAD): boolean on the periodic sheet with Manifold in
  float64 keeps RVE-face nodes periodic to `1e-16`; copy the `-` face triangulation onto the
  `+` face (nodes already match), then gmsh on the discrete surface (merge STL, remove
  duplicate nodes, `createTopology`, one volume per body) gives a periodic tet mesh in ~1–3 s
  passing `is_periodic(1e-8)`. Interior-only remesh (mmgs with required boundary, or
  trueform `preserve_boundary`) raises SICN mean from 0.53 to 0.71–0.82.
- Fully remeshed periodic surface: decimate boundary-curve nodes on the `-` faces by arc
  length, apply the same collapses on `+`, remesh the interior with mmgs (required
  boundary), rebuild each planar face from its loops in gmsh (transfinite lines), copy to `+`
  reversed, then volume mesh. Gyroid res 40: 260k tets, SICN mean 0.815.
- gmsh `classifySurfaces` + `createGeometry` + `setPeriodic` on discrete geometry is not
  periodic-aware ("Different number of points for periodic correspondence"); netgen
  `Identify` is CAD-only; mmg has no periodic mode; CGAL `Periodic_3_mesh_3` is the only
  native torus mesher (no maintained Python wheels).
- Corner bodies of a few triangles left by the clip are legitimate matter crossing the cell
  corner (verify with a half-period shift); removing them breaks periodicity.
- Known microgen bug: `_check_output_mesh_periodicity` (`mesh.py:288`) calls
  `getNodes(dim=3)` without `includeBoundary=True` and can reject periodic meshes.

## CAD kernels and alternative backends (evaluations, dated)
- Per-triangle BREP (`mesh_to_shell_brep`): 5 OCP calls per triangle, ~51 s for a gyroid at
  res 30; sewn shell 12 s for 52k triangles, STEP 68 MB; `mesh_to_shape` (one tessellated
  face) is milliseconds but export-only.
- Manifold (manifold3d, Apache-2.0, 2026-09-14): exact float64 booleans in ~10–70 ms,
  per-operand labels through `run_original_id`, needs outward orientation and `simplify(1e-6)`
  before gmsh; no BREP, no remesh.
- trueform (2026-09-14): fastest and has a boundary-preserving remesh, but PolyForm
  Noncommercial licence → never a dependency of GPLv3 microgen.
- netgen-mesher 6.2.2607 + netgen-occt 7.8.1 (LGPL, 2026-09-16): `netgen.occ` covers every
  OCP call in `microgen/cad/` except `Poly_Triangulation` faces and `gp_GTrsf` non-uniform
  scaling; `Identify` gives exactly periodic multi-material tet meshes for CAD-primitive
  RVEs (box − sphere: 0.3 s, mismatch 0.0); gotchas: `HalfSpace(p, n)` keeps the side
  opposite to `n`, `Solid()` does not reorient, `Triangulation()` binding broken, no Linux
  aarch64 pip wheel, Python ≥ 3.10.
- pyvista-manifold converts through float32: RVE-face nodes drift `~3e-8` relative → fails
  `is_periodic(1e-8)` for RVEs of size ≳ 10 in coordinate units.

## Hand-off to the solvers (simcoon / fedoo)
- `BoxMesh.closest_points_on_boundaries` and the face/edge/corner node sets feed periodic
  boundary conditions; the pairing assumes exact node correspondence (`1e-8`), so a
  non-periodic mesh must be flagged before export, not repaired downstream.
- fedoo's `PeriodicBC` adds mean-strain global DOFs in shear-angle convention (factor 2 on
  shear components) and eliminates the `+` faces: the microgen RVE `dim` is the translation
  vector it needs. simcoon's homogenization reads `Mat{i}` physical groups by index: keep
  phase ordering stable between `mesh()` calls.
- Effective properties are computed on the RVE volume `∏ dim`, including voids: report
  the solid fraction alongside any stiffness.
