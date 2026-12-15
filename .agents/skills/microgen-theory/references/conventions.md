# microgen conventions for derivations

Confirm in the cited file before relying on any line (captured 2026-09-30, `chore/tier2-api`
at `1ae1c42`).

## Implicit field
- `Field = Callable[(x, y, z) -> array]` on numpy arrays of equal shape
  (`microgen/shape/_types.py`). **Negative inside.** `Shape` docstring: "f(x, y, z) < 0
  means inside". `Phase`: the solid is `{p : field(p) < iso}`, `iso = 0.0` by default.
- Most fields are **level sets, not signed distances**: TPMS nodal functions, spinodoid
  cosine sums, smooth booleans. `implicit_ops.normalize_to_sdf` rebuilds a distance-like
  field by finite differences (`_fd_sdf`); use it before offsetting by a length.
- Booleans (`implicit_ops.py`): union `min(f, g)`, intersection `max(f, g)`, difference
  `max(f, -g)`, complement `-f`; smooth versions use `_smooth_min/_smooth_max` with blending
  radius `k`; `shell(shape, thickness)` = `|f| - t/2`; `repeat(shape, period)` folds the
  domain with `mod`; `blend` interpolates two fields. Bounds of a composition come from
  `_merge_bounds`.
- Primitives bake `center` and `orientation` into the field at construction
  (`Polyhedron._setup_frep_field`: `f(p) = max_k n_k · (p - c_k)`, normals auto-flipped
  outward from the centroid); `orientation` is Euler `ZXZ` in degrees or a scipy `Rotation`.

## Bounds, period, grids
- `BoundsType = (xmin, xmax, ymin, ymax, zmin, zmax)` (PyVista order). Primitives add a
  margin around the exact AABB (Box dim 1 → bounds ±0.65).
- `PeriodType = (Lx, Ly, Lz)`; `Tpms` and `Spinodoid` set it to `cell_size * repeat_cell`;
  `Phase.rotate` and `Shape.rotate` set it to `None`; translation keeps it (`Phase`), but
  `Shape.translate(inplace=False)` currently drops it (open gap).
- Sampling: `Rve.grid(resolution)` and `Shape` build `pv.StructuredGrid` from
  `np.meshgrid(x, y, z, indexing="ij")`; scalars are reshaped `(res, res, res)` with
  `order="F"` (`phase.py` moments). The grid has `resolution + 1` points per axis in
  `Spinodoid` (both endpoints of the periodic cell) — check each class.
- Surface extraction: `clip_scalar` / `extract_surface` on the structured grid keeps float64
  and exact face-plane coordinates; `contour()` on `pv.ImageData` returns float32 (breaks
  `is_periodic` at mm scale). Marching-cubes normals of TPMS sheets point inward
  (`signed_volume < 0`); use `abs(mesh.volume)`.

## TPMS (`microgen/shape/tpms.py`, `surface_functions.py`)
- Surface functions are nodal approximations `F(x, y, z) = 0` with period `2π` in each
  direction (gyroid `sin x cos y + sin y cos z + sin z cos x`, Schwarz P `cos x + cos y +
  cos z`, Schwarz D, Neovius, Schoen IWP, Schoen FRD, Fischer–Koch S, PMY, Lidinoid,
  split P; honeycomb variants are 2D functions extruded along z). Written with
  `autograd.numpy` so gradients are available.
- Scaling: `x -> 2π (x + φ_x) / L_x` with `phase_shift` `φ` and `cell_size` `L` (per axis);
  `repeat_cell` tiles the unit cell. Confirm the exact argument in `_compute_tpms_field`.
- Parts: `sheet` = `{ |F| ≤ offset/2 }`, `lower_skeletal` = `{ F ≤ -offset/2 }`,
  `upper_skeletal` = `{ F ≥ offset/2 }`, `surface` = `{ F = 0 }` (thin surface for
  `Sweep`/shells). `offset_lim["sheet"] = (0, 2 max|F|)`, `offset_lim["skeletal"] =
  (2 min F, 2 max F)`. `offset` may be a scalar, an `OffsetGrading`, or a callable field
  (graded thickness re-evaluated on the marching-cubes grid).
- `density` (0, 1) is the solid volume fraction of the chosen part; `offset` is solved from
  it numerically (slower); `offset` and `density` are mutually exclusive.
- `CylindricalTpms` / `SphericalTpms` map Cartesian unit-cell coordinates onto
  `(r, θ, z)` / `(r, θ, φ)` with an integer number of cells around the circumference (the
  angular period must divide `2π`); `Infill` / `GradedInfill` intersect a TPMS with an
  arbitrary surface mesh; `Sweep` transports the field along a curve.

## Spinodoid (`spinodoid.py`, `_frep_grf.py`)
- Gaussian random field `f(x) = Σ_i A_i cos(k_i · x + φ_i)` with modes `k_i = 2π m_i / L`,
  `m_i ∈ Z³` (reciprocal lattice) → **exactly periodic on `L = cell_size`**, bit for bit.
- Spectrum: white noise filtered by a Gaussian shell centred at `k0` with width `bandwidth`,
  anisotropy `(a_x, a_y, a_z)` through `K_eff² = (a_x K_x)² + (a_y K_y)² + (a_z K_z)²`;
  Hermitian pairs `(m, -m)` reduced to one real cosine each (`_lex_positive_modes`); modes
  kept when `|F̂| > threshold · max|F̂|` (`mode_amplitude_threshold = 1e-3`).
- Solid: the docstring says `f(x) ≥ offset` is inside; the `Shape` convention needs the
  stored `_field` to be `offset - f` (or equivalent). **Verify the sign in the tree before
  composing a spinodoid with other shapes.** `density` → `offset` through
  `compute_threshold_for_porosity` (inverse marginal of the Gaussian field, Monte Carlo on
  the callable).
- `resolution` = FFT grid per cell (`resolution + 1` grid points to cover both endpoints).

## Lattices and Voronoi
- Strut lattices: union of `Cylinder` struts between `base_vertices[strut_vertex_pairs]`
  plus optional `Sphere` joints, intersected with the unit cube, scaled by `cell_size`;
  `density` solved on `strut_radius` with `scipy.optimize.root_scalar`. `generate_implicit()`
  composes the same primitives with `| &` (volume must match the CAD within grid error).
- Voronoi: Neper `.tess` → `Polyhedron` per cell (convex, half-space SDF); periodic
  tessellations come from Neper's `-periodic` option, microgen does not re-periodize them.

## RVE and periodicity
- `Rve(center, dim, pbc)`, `min_point = center - dim/2`, `max_point = center + dim/2`,
  `pbc` per axis (default all `True`); frozen dataclass.
- A mesh is **periodic** when, for every axis with `pbc`, the nodes on the `-` face translated
  by `dim` coincide with nodes on the `+` face within `tol = 1e-8` (`mesh.is_periodic`,
  `BoxMesh._construct` binning). Faces, edges (12) and corners (8) are classified by the
  same binning; `NonBoxMeshError` if a bbox corner has no node.
- CAD periodic wrap (`periodic.py`): cut by the six RVE planes, keep the inside pieces,
  translate the outside pieces by `∓dim` along the crossed axes (face: 2 pieces, edge: 4,
  corner: 8), intersect with `rve.box`, fuse. A body straddling both faces of an axis is left
  alone with a warning.
- gmsh `mesh_periodic`: pairs BREP faces by bounding box on opposite sides and applies
  `setPeriodic` with the affine translation `dim`; the output is checked with `is_periodic`
  (`_check_output_mesh_periodicity`, currently reads interior nodes only — known false
  negative).
- Torus view (multi-agent review 2026-09-14): a periodic mesh is a mesh on the 3-torus with a
  single node set plus integer offsets; box faces are a chart artefact. Equivariant
  operations are periodic for free (periodic-grid marching cubes with indices mod N, exact
  booleans on periodic operands, CVT); greedy remeshers (mmg, trueform, gmsh) are not;
  27-copy tiling then cropping is not.

## Meshing and quality
- gmsh: `Mesh.Algorithm3D = 10` (HXT) with `General.NumThreads` for speed; `setOrder(2)`
  for quadratic tets; physical groups `Mat{i}` per phase; `.msh` v2 or v4.
- Quality: SICN (signed inverse condition number) mean and count `< 0.1`; netgen tets are
  negatively oriented by default (permute `[0, 2, 1, 3]` before computing).
- mmg (`Mmg` wrapper, `remesh_keeping_boundaries_for_fem`): `hsiz` constant size, `hausd`
  Hausdorff distance to the boundary, `hgrad` gradation, `hmin`/`hmax`; boundary triangles
  declared **required** to freeze them; mmgs with required edges and vertices gives zero
  boundary drift; mmg's `-ls 0` pass on the metric file is inert (positive sizes).
- OCCT: `Precision::Confusion() = 1e-7`; sewing tolerance `1e-6 × bbox diagonal`;
  `BRepAlgoAPI_Splitter.SetFuzzyValue(1e-4)` for tessellated tools; `Poly_Triangulation`
  faces export to STEP AP242 but cannot be boolean operands.
