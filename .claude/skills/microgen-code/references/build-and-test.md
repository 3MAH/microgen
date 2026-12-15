# Build and test recipes (macOS arm64 dev machine)

Verify before use: environments and paths move. Facts below were checked on 2026-09-30.

## Environments

| env | python | microgen | CAD | mesh stack | use for |
|---|---|---|---|---|---|
| `base` (`~/miniconda3`) | 3.10.16 | editable → this checkout | **cadquery-ocp 7.7.2** (OCP) | gmsh 4.15.0, pyvista 0.47.1, vtk 9.3.1, mmgpy 0.8.0, meshio | the only local env that runs the `[cad]` tests |
| `3mah` | 3.13.13 | editable → this checkout | none | gmsh 4.15.2, pyvista 0.48.0, vtk 9.6.1, meshio 5.3.5 | core / no-CAD runs, newer PyVista |
| scratch `uv venv` (session scratchpad) | 3.12 | `--no-deps -e .` | netgen-occt 7.8.1 via `netgen-mesher` | pyvista, gmsh, manifold3d, mmgpy | backend evaluations only; never install evaluation deps in `base` or `3mah` |

```bash
source "$(conda info --base)/etc/profile.d/conda.sh" && conda activate 3mah   # or stay in base
python -c "import microgen, sys; print(sys.version.split()[0], microgen.__file__)"  # must print the checkout
```

- `pip show microgen` reports `1.4.0.dev0` while `pyproject.toml` says `2.0.0b1`: the
  editable metadata is stale, never use it as evidence of what is installed.
- `mmg3d_O3` / `mmgs_O3` / `mmg2d_O3` and `neper` are **not** on `PATH`: `tests/test_remesh.py`
  (`USE_MMG`) and `tests/test_sample.py` (`USE_NEPER`) skip. `gmsh` CLI is at
  `~/miniconda3/bin/gmsh`. `mmgpy` (Python) is in `base` only.
- `timeout` is not a macOS command: use pytest's own limits or run in the background.

## Running tests

```bash
python -m pytest tests/test_<one>.py -x -q -p no:cacheprovider        # one file
python -m pytest -n auto -q                                           # what the CI `cad` job runs (475 tests)
python -m pytest tests/test_cad_optional.py tests/shapes/test_implicit_ops.py tests/shapes/test_tpms_frep.py -q   # CI `core-no-cad` job
```

- `tests/conftest.py` converts OCP `ImportError`/`ModuleNotFoundError` into skips: a clean
  run in `3mah` says nothing about the CAD path. Run CAD-touching tests in `base`.
- Let the user run the full suite and heavy tests; propose the command, do not launch it
  unasked. Heavy ones: `tests/test_mesh_periodic.py` (gmsh on STEP), `tests/test_remesh.py`
  (mmg), `tests/test_spinodoid.py`, `tests/shapes/test_tpms.py`, `tests/test_periodic.py`.
- Tests are plain functions with `@pytest.mark.parametrize`; no custom markers, no fixtures
  beyond `tmp_path`. Files written to `tmp_path`, never to the checkout.
- Lint-style tests to keep green after any refactor: `tests/test_no_top_level_ocp_imports.py`
  (AST walk of `microgen/`), `tests/test_cad_optional.py` (import without OCP).

## Templates to imitate

| need | file |
|---|---|
| implicit field sign, bounds and boolean composition | `tests/shapes/test_implicit_ops.py`, `tests/shapes/test_primitive_implicit.py` |
| `period` invariant on TPMS / spinodoid | `tests/shapes/test_shape_period.py` |
| Phase constructors, pieces, transforms (non-inplace only so far) | `tests/test_phase_constructors.py`, `tests/test_phase_pieces.py`, `tests/test_phase.py` |
| CAD volume / centre reference (sphere, box, ellipsoid) | `tests/test_phase.py`, `tests/shapes/test_shapes.py` |
| periodic split on face / edge / corner | `tests/test_periodic.py` |
| gmsh periodic mesh + `is_periodic` | `tests/test_mesh_periodic.py`, `tests/test_is_periodic.py` |
| BoxMesh node sets and `NonBoxMeshError` | `tests/test_box_mesh.py` |
| optional-binary skip pattern | `tests/test_remesh.py` (`USE_MMG`), `tests/test_sample.py` (`USE_NEPER`) |
| OCP-optional import behaviour | `tests/test_cad_optional.py` |

## Formatting, docs, CI

```bash
pre-commit run --files $(git diff --name-only)      # ruff, ruff-format, codespell, pydocstringformatter, pyupgrade
python examples/run_examples.py -n auto --no-mmg     # what integration.yml runs without mmg
pip install '.[docs,cad]' && make -C docs html       # build-docs.yml (needs libglu on Linux)
```

- CI (`.github/workflows/`): `build-and-test.yml` = `core-no-cad` (3 OS × py3.10/3.14,
  `uv sync --extra dev`, forces `vtk>=9.4 pyvista>=0.47`, 3 test files) + `cad` (`uv sync
  --extra dev --extra cad`, `pytest --numprocesses=auto`); `integration.yml` = `run-examples`
  with and without mmg; `build-docs.yml`; `pre-commit.yml`; packaging workflows
  (`pypi`, `conda`, `mmg`, `neper`) are manual.
- `environment.yml` (conda dev env) pulls `ocp` and `mmg`; `conda.recipe/meta.yaml` must stay
  in sync with `pyproject.toml` extras when a dependency changes.
- Examples are executed as scripts; anything opening a window must guard with
  `pyvista.OFF_SCREEN`. Examples that need mmg live under `examples/Mesh/` and are excluded
  by `--no-mmg`.

## Benchmarks worth knowing (re-measure before trusting, M2 Max)

- `Tpms.generate_cad` on a gyroid at resolution 30: ~51 s (per-triangle BREP), `BRepAlgoAPI_Cut`
  with a box: ~15 s. Mesh-based booleans (Manifold) on the same: ~12 ms.
- gmsh periodic tet mesh on a frozen periodic surface (gyroid res 40): ~1–3 s, SICN mean 0.53
  frozen, 0.71–0.82 after interior remesh.
- Netgen periodic mesh of box − sphere, two materials, `maxh=0.08`: 0.3 s, periodic to 0.0.
