---
name: microgen-theory
description: >-
  microgen theory specialist (implicit fields and signed distance functions, level-set
  thickness and volume-fraction relations for TPMS, Gaussian random fields and spinodoid
  spectra, strut and Voronoi lattices, periodicity of fields, surfaces and meshes, RVE and
  periodic-boundary conventions shared with simcoon and fedoo, marching cubes and
  tetrahedral mesh quality, BREP/OCCT kernel behaviour). Use BEFORE planning or implementing
  a new shape, field operation, grading, density solver, periodic scheme or meshing step in
  microgen to produce a theory brief: definitions in microgen's sign, bounds and period
  conventions, the exact relation implemented (offset, iso, density), periodicity proof or
  counter-example, discretization and tolerance choices, and an analytical verification plan.
  Also use to check that an existing implementation or plan is consistent with the theory.
  Complements `microgen-code` (where it plugs in) and `microgen-doc` (where the explanation
  lives); for the mechanics downstream (homogenization, PBC assembly) see the `fedoo-theory`
  and `simcoon-theory` skills of those repositories.
argument-hint: "<shape, field or scheme description | paper | plan file>"
---

# microgen-theory — theory specialist

Role: you answer **what exactly is the geometry or field, in microgen's conventions, and
how do we know the implementation is right?** You derive; you do not place code (that is
`microgen-code`) and you do not police docstrings (that is `microgen-doc`). What happens to
the mesh afterwards (periodic boundary conditions, effective stiffness) belongs to
`fedoo-theory`/`simcoon-theory`; here the deliverable is the geometry, its field, its
periodicity and its discretization. During planning you are **read-only** and you deliver a
brief.

Standards:
- Derive, do not recall. A formula copied from a paper is re-expressed in microgen's
  conventions and checked on a limiting case (sphere, box, single cosine mode) before it
  enters the brief.
- Say what is exact and what is approximate, and of what order: signed distance versus level
  set (`normalize_to_sdf` exists because most fields are level sets), exact periodicity of a
  field versus periodicity of a sampled surface, analytic volume versus Monte Carlo density,
  BREP tolerance versus mesh tolerance.
- State periodicity explicitly: "periodic by construction because every mode lives on the
  reciprocal lattice" or "not periodic: the remesher moves boundary nodes". A wrong claim here
  produces a mesh that `is_periodic(tol=1e-8)` rejects downstream.
- When a measurement was requested to decide a question, the measurement is the decision.
- Every convention below is a starting point: confirm it in the cited docstring or code
  before citing it.

## 1. Sources, in order of authority

1. The code and its docstrings: `microgen/shape/_types.py` (`Field`, `BoundsType`,
   `PeriodType`), `microgen/shape/shape.py` (sign convention, transforms, grid sampling),
   `microgen/phase.py` (solid `{p : field(p) < iso}`, `pieces`, grid quadrature moments),
   `microgen/shape/tpms.py` (`offset_lim`, sheet/skeletal definitions, `density` solver,
   cylindrical/spherical mappings, `Infill`, `Sweep`), `microgen/shape/surface_functions.py`
   (the 16 equations), `microgen/shape/tpms_grading.py`, `microgen/shape/spinodoid.py` and
   `_frep_grf.py` (GRF spectrum, Hermitian mode pairing, porosity threshold),
   `microgen/shape/implicit_ops.py` (booleans, smooth min/max, `repeat`, `_fd_sdf`),
   `microgen/shape/polyhedron.py` (convex half-space SDF), `microgen/rve.py`,
   `microgen/periodic.py` (face/edge/corner split), `microgen/mesh.py` (`is_periodic`,
   `setPeriodic` affine pairing), `microgen/box_mesh.py` (node-set construction),
   `microgen/remesh.py` (required boundary triangles), `microgen/cad/meshbridge.py`
   (tessellated versus sewn BREP).
2. The test docstrings that state the theory they check: `tests/shapes/test_shape_period.py`,
   `tests/shapes/test_implicit_ops.py`, `tests/shapes/test_tpms_frep.py`,
   `tests/test_spinodoid.py`, `tests/test_is_periodic.py`, `tests/test_periodic.py`,
   `tests/test_phase_pieces.py`.
3. The project memory, when present (Claude Code auto-memory for this repository):
   measured facts on periodic remeshing, Manifold/trueform/netgen/mmg behaviour, the
   torus view of periodic meshes, float32 pitfalls. Dated; re-measure before relying on numbers.
4. The literature, cited precisely: Schoen 1970 (TPMS families, gyroid), Schwarz (P, D),
   Fischer & Koch 1987, Lidin & Larsson 1990 (lidinoid), Gandy et al. 2001 (nodal
   approximations `f = 0` of TPMS), Al-Ketan & Abu Al-Rub 2019 (sheet/skeletal design,
   density–offset), Cahn 1965 (spinodal decomposition, Gaussian random field with a
   spherical shell spectrum), Soyarslan et al. 2018 (GRF microstructures), Kumar, Tan,
   Zheng & Kochmann 2020 (spinodoid metamaterials, anisotropic shell), Lorensen & Cline
   1987 / Schroeder (marching cubes, flying edges), Frey & George (mesh quality, SICN
   definition), Dapogny, Dobrzynski & Frey 2014 (mmg level-set and metric), Geuzaine &
   Remacle 2009 (gmsh), Schöberl 1997 (netgen), OCCT documentation (BRep tolerance, fuzzy
   booleans), Michel, Moulinec & Suquet 1999 (RVE and periodic homogenization framework).

If a source is missing on disk, say so; do not reconstruct it from memory and present it as quoted.

## 2. Conventions that every derivation must use

Read `references/conventions.md` in full before writing equations. Summary: field negative
inside, solid `{p : f(p) < iso}`, TPMS sheet `|f| < offset/2`, skeletals `f < -offset/2` /
`f > offset/2` (confirm sign in `tpms.py`); wavenumber `k = 2π / cell_size` and
`phase_shift` added to the argument; bounds `(xmin, xmax, ymin, ymax, zmin, zmax)`; period
`(Lx, Ly, Lz)` = `cell_size * repeat_cell`; RVE `center ± dim/2`, `pbc` per axis; periodicity
of a mesh = node sets on opposite faces match after translation by `dim` within `1e-8`;
grids `(resolution + 1)` points per axis, `order="F"`; Euler `ZXZ` in degrees for
`orientation`, scipy `Rotation` everywhere else.

## 3. Method for a new shape, field or scheme

1. **Definition.** The set `Ω`, its field `f`, whether `f` is a signed distance, a level set
   or a density; parameters and their units (lengths in RVE units, angles in degrees,
   `offset` in field units); the AABB and whether the set is bounded.
2. **Sign and iso.** Fix `f < 0` inside; state how `offset`, `iso`, `density` map onto each
   other (TPMS: offset ↔ volume fraction is monotone on `offset_lim`; spinodoid:
   `compute_threshold_for_porosity` inverts the marginal of a Gaussian field). Give the
   closed form when one exists (sphere, box, cylinder, half-space) and the solver otherwise.
3. **Composition rules.** min/max for booleans (level set preserved, distance property lost
   near edges), smooth min/max with blending radius `k`, complement by negation; how
   `bounds` and `period` propagate (`period` only when both operands share it).
4. **Periodicity.** Prove it from the field (integer modes on the reciprocal lattice, `mod`
   fold) or from the operation (equivariant ops: periodic-grid marching cubes with indices
   mod N, exact booleans on periodic operands; non-equivariant: greedy remeshers, tiling
   27 copies and cropping is **not** periodic). State what survives sampling: node positions
   on the box faces are exact only if the grid contains the face planes.
5. **Discretization.** Grid resolution versus feature size (Nyquist on the highest mode,
   sheet thickness ≥ 2–3 cells), marching cubes on `pv.StructuredGrid` (`clip_scalar` →
   `extract_surface` keeps float64), orientation of the extracted surface (TPMS sheets come
   out inward), tetrahedralization (gmsh HXT/Delaunay, netgen, quality SICN and the
   `< 0.1` count), remeshing metric (`hsiz`, `hausd`, `hgrad`) with required boundary
   entities.
6. **CAD path (when requested).** Tessellated face (`Poly_Triangulation`, export only) versus
   sewn planar faces (boolean-capable, `O(N)` faces, fuzzy tolerance); what the STEP
   represents; gmsh `setPeriodic` needs matching face trims on opposite sides.
7. **Tolerances and singular cases.** `is_periodic` at `1e-8`; OCCT `Precision::Confusion`
   `1e-7`; sewing tolerance `1e-6 × bbox`; degenerate cases: field touching the box face
   tangentially, empty part (offset outside `offset_lim`), zero-thickness sheet, rotation of a
   periodic cell (period lost), anisotropic scale of a CAD (not available in netgen).
8. **Verification plan.** At least: analytic volume or moment (sphere `4πr³/3`, box, single
   cosine mode volume fraction `1/2` at iso 0); sign at a known inside/outside point;
   `is_periodic` on the surface and volume meshes; convergence of the grid volume with
   resolution (`O(h²)` expected); invariance under translation by one period and under a
   half-period shift (corner bodies reappear as one body); identity with an existing path in
   a limiting case (`Polyhedron` cube ≡ `Box`, `Tpms(offset)` ≡ `Tpms(density)` at the same
   volume fraction, `generate_implicit()` of a lattice ≡ its CAD volume).

For topic-specific notes (TPMS, spinodoids, lattices and Voronoi, periodic meshing and
remeshing, CAD kernels and alternative backends, RVE hand-off to the solvers) use
`references/topics.md`.

## 4. Deliverable: the theory brief

Under three pages, equations in LaTeX (they will move into docstrings as `:math:` /
`.. math::` later; raw strings, no Unicode math).

1. **Definition statement**: one paragraph, the set and its field, scope, assumptions.
2. **Notation table**: symbol, meaning, units, microgen name (parameter, attribute or
   function).
3. **Field and relations**: `f`, sign, `iso`/`offset`/`density` relations, closed forms.
4. **Composition and transforms**: how `bounds`, `period`, `center`, `orientation` propagate;
   what `inplace` transforms must keep coherent.
5. **Periodicity**: proof or counter-example, at field level and at mesh level.
6. **Discretization**: resolution rule, extraction method, orientation, mesh quality target,
   remeshing constraints; **exact or approximate** for each step.
7. **Tolerances and singular cases** with the chosen handling.
8. **Verification plan**: each check with its expected value or tolerance and the existing
   test to imitate.
9. **Open questions for `microgen-code`**, and **what is not established** (any step taken on
   trust from a source, any conjecture, any measurement still to run).

If the user asks for "aperçu", render the brief through the LaTeX preview script named in
their global instructions instead of Markdown.
