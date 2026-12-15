# Feature checklists

Resolve every item to a real path in the current tree before putting it in a brief.
Captured on 2026-09-30 (`chore/tier2-api` at `1ae1c42`): re-grep before citing.

## A. New implicit primitive / `Shape` subclass

- [ ] Reuse audit: can it be a composition (`implicit_ops`, `from_field`, `box`) or an option
      on an existing primitive (`Polyhedron` already does any convex cell)?
- [ ] Subclass `Shape`; call `super().__init__(center=, orientation=, **kwargs)`; build the
      field in a `_setup_*_field` that bakes `center` and `orientation` into world
      coordinates (pattern `polyhedron.py`, `box.py`); **negative inside**; set `_bounds`
      as `(xmin, xmax, ymin, ymax, zmin, zmax)` with the margin the siblings use.
- [ ] `generate_cad` only if a native OCCT primitive exists (`cad/primitives.py`); otherwise
      rely on the base delegator to `cad.shape_to_cad`. Lazy OCP import, `require_cad()`.
- [ ] `generate_surface_mesh(bounds=, resolution=)` honours both kwargs (silent-ignore was a
      bug fixed in PR 3): either inherit the base or forward them.
- [ ] Transforms: if the class stores native parameters (`dim`, `radius`, `radii`, `height`)
      decide how `scale(inplace=True)` updates them; today the base only rescales the field.
- [ ] Export in `microgen/shape/__init__.py` **and** `microgen/__init__.py` `__all__`; add an
      `.. automodule::` block in `docs/microgen.shape.rst`; example under `examples/BasicShapes/`.
- [ ] Tests: field sign at centre and outside, analytical volume from `generate_surface_mesh`
      (`abs(mesh.volume)`), CAD volume when applicable, `translate/rotate/scale` centre
      propagation (`tests/shapes/test_default_mesh_methods.py`), works without OCP.

## B. New TPMS surface function or grading

- [ ] `surface_functions.py`: `def name(x, y, z) -> array` with `autograd.numpy`, unit cell
      of period `2π`, docstring with the `.. math::` equation and a `.. jupyter-execute::`
      block (rendered by the docs build, keep `resolution` small); add it to the list in the
      `Tpms` class docstring.
- [ ] Check `offset_lim` and the density solver still converge (`Tpms(density=...)` uses
      Monte Carlo / root finding on the field); honeycomb-type functions are 2D-extruded.
- [ ] Grading: subclass `OffsetGrading` (`tpms_grading.py`), implement `compute_offset` and
      override `as_field` if it needs connectivity; the F-rep path re-evaluates it on the
      marching-cubes grid.
- [ ] `period` stays `cell_size * repeat_cell`; `phase_shift` semantics unchanged.
- [ ] Tests in `tests/shapes/test_tpms.py` / `test_tpms_frep.py` / `test_tpms_grading.py`;
      example in `examples/TPMS/`; static image in `docs/_static/examples/` if the gallery page
      shows it.

## C. New implicit operation

- [ ] Lives in `microgen/shape/implicit_ops.py`; takes and returns `Shape`; bounds via
      `_merge_bounds`; keep the signed-distance property or document that the result is a
      level set (`normalize_to_sdf` exists to repair it).
- [ ] Periodicity: propagate `period` only when both operands share it; `repeat` folds the
      domain with `mod`, `blend` and `smooth_*` need matching periods.
- [ ] Operator sugar on `Shape` (`__or__`, `__and__`, `__sub__`, `__invert__`) only for the
      four booleans; new ops stay functions (also re-exported as `microgen.implicit_ops`).
- [ ] Tests in `tests/shapes/test_implicit_ops.py` (sign, bounds, commutation with translate).

## D. New `cad/` helper or OCP bridge

- [ ] Belongs in `microgen/cad/{shape,primitives,topo,meshbridge,io}.py`; re-export in
      `cad/__init__.py` `__all__`; OCP imports inside the function (`# noqa: PLC0415`) even
      inside `cad/` (keeps `import microgen.cad` importable without OCP).
- [ ] Return `CadShape`; accept `CadShape` or raw `TopoDS_Shape` via `hasattr(s, "wrapped")`
      as `topo.py` does; casts through `_topods_cast`.
- [ ] Booleans on tessellated shells need real planar faces (`mesh_to_shell_brep`) and
      `SetFuzzyValue` on the splitter; `mesh_to_shape` is export-only.
- [ ] Cost: state OCP calls per triangle (the per-triangle path is 5 calls/triangle) and
      STEP size; prefer a single C++ call (`Poly_Triangulation`, `BRepBuilderAPI_Sewing`).
- [ ] Tests skip cleanly without OCP (conftest) and `tests/test_no_top_level_ocp_imports.py`
      stays green; `tests/test_cad_optional.py` if the public entry point changes.
- [ ] Do not add a second CAD backend: `Phase._materialise_cad()` is the single seam.

## E. `Phase` API change

- [ ] Exactly one live representation at construction; derived ones lazy and cached; every
      mutation ends with `_invalidate_derived()`; `copy()` deep-copies `_cad`,
      `_surface_mesh`, `_cached_grid`.
- [ ] Transforms: PyVista names and `inplace=False`; `rotate(rotation: Rotation | 3x3,
      point=None)`; update field + bounds, CAD, surface mesh, cached grid together; reset
      `period` on rotation; `tile` stays a producer.
- [ ] Field-backed and CAD-backed branches both implemented (or `NotImplementedError` with
      the alternative named, as `tile` does).
- [ ] Call sites: `operations.py`, `periodic.py`, `mesh.py`, `strut_lattice/abstract_lattice.py`,
      examples (`examples/ImplicitShapes/gyroid_implicit_phase.py`), tutorials.
- [ ] Tests: `tests/test_phase*.py`; add the `inplace=True` case and the CAD/field coherence
      check (volume from `surface_mesh()` versus `cad.volume()`).

## F. Meshing / remeshing step

- [ ] gmsh stays confined to `microgen/mesh.py`; mmg via `external.Mmg` (binaries) or the
      `remesh.py` pipeline; no new mesher import elsewhere without rung-7 approval.
- [ ] Periodicity: input check `is_periodic(coords, tol)`, output check after the mesher
      (`_check_output_mesh_periodicity`: fix `getNodes(dim, includeBoundary=True)` if touched);
      boundary triangles required when remeshing (`_add_required_triangles_to_mesh_file`).
- [ ] Physical groups named `Mat{i}` by phase index (`_initialize_mesh`); `BoxMesh` and
      `SingleMesh` read `.msh` through pyvista/meshio: keep `msh_file_version` semantics.
- [ ] Element orientation: verify signed tet volumes when importing from a new mesher.
- [ ] Tests: `tests/test_mesh.py`, `test_mesh_periodic.py`, `test_remesh.py` (skip without
      mmg), `test_box_mesh.py`; example under `examples/Mesh/` (excluded by `--no-mmg` if mmg).

## G. New lattice type

- [ ] Subclass `AbstractLattice` (`strut_lattice/abstract_lattice.py`): `_generate_base_vertices`,
      `strut_vertex_pairs`, `_DEFAULT_STRUT_HEIGHTS`; `CustomLattice` for user-provided
      vertices/pairs. Density via `root_scalar` on `strut_radius`.
- [ ] `generate_implicit()` composition must match `generate_cad()` volume within grid error
      (`tests/test_implicit_voronoi_lattice.py` pattern in `tests/shapes/test_lattice.py`).
- [ ] Export in `strut_lattice/__init__.py`, `shape/__init__.py`, `microgen/__init__.py`;
      add to the `:exclude-members:` list of `docs/microgen.shape.rst` and to
      `docs/microgen.shape.strut_lattice.rst`; example under `examples/Lattices/`.

## H. External tool wrapper (`external.py`)

- [ ] `shutil.which` probe + explicit error (`MmgError` pattern); subprocess with
      `check=True`, no shell; temp files via `NamedTemporaryFile`; CLI flags mirrored verbatim
      (file is ruff-excluded for that reason).
- [ ] Tests skip when the binary is absent (`USE_MMG`, `USE_NEPER`); CI installs mmg through
      `environment.yml`, neper is commented out.

## I. Dependency, packaging or CI change

- [ ] `pyproject.toml` deps/extras, `environment.yml`, `conda.recipe/meta.yaml`, README
      install section and capability table, `docs/Install.rst`, `_install.py` hint text —
      all in the same PR.
- [ ] Python range `>=3.10` (classifiers 3.10–3.14); check wheels for cp310 and Linux
      aarch64 before adopting a compiled dependency (netgen has none; cadquery-ocp-novtk 8.x
      drops 3.10).
- [ ] CI matrix: `core-no-cad` must still pass without the extra; add the new extra to the
      `cad` job or a new job; `build-docs.yml` installs `.[docs,cad]`.
- [ ] Licence compatible with GPLv3 microgen used by companies (LGPL/Apache/MIT yes;
      PolyForm Noncommercial no).
- [ ] Record the decision in memory and in the PR description; the user decides.
