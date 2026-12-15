# microgen — instructions for AI coding agents

This file is tool-agnostic (Codex, Claude Code, Cursor, Gemini CLI, Copilot…).
`CLAUDE.md` only imports it.

## Project

microgen generates microstructures for mechanics: implicit shapes (negative inside),
TPMS, spinodoids, strut lattices, phases and RVEs, CAD through OCP (optional `[cad]`
extra), and periodic meshing with gmsh / mmg / neper.

- `microgen/shape/`: `Shape`, implicit operations, primitives, TPMS, spinodoid, lattices.
- `microgen/phase.py`, `microgen/rve.py`: phases and RVE.
- `microgen/cad/`: the **only** package allowed to import OCP at module level.
- `microgen/operations.py`, `microgen/periodic.py`: CAD operations and periodic split.
- `microgen/mesh.py`, `microgen/remesh.py`, `microgen/external.py`, `microgen/box_mesh.py`:
  meshing and external tools.
- `tests/`: plain pytest. `docs/`: Sphinx. `examples/`: scripts run by
  `examples/run_examples.py`.

The full code map and engineering rules are in the `microgen-code` skill.

## Skills

Project skills live in `.agents/skills/` (`.claude/skills` is a symlink to it).
Load the matching skill before starting the work:

| Skill | Use it |
|---|---|
| `microgen-theory` | before planning a new shape, field operation, grading, density solver, periodic scheme or meshing step: definitions in microgen conventions, periodicity, tolerances, verification plan |
| `microgen-code` | before implementing a feature (primitive, TPMS function, implicit op, Phase constructor or transform, CAD helper, periodic split, meshing step, lattice, external wrapper, dependency), or to review a plan/diff against the architecture rules |
| `microgen-doc` | to review or fix docstrings, comments, `docs/*.rst`, README, examples and the CHANGELOG |

For the mechanics downstream, see the `fedoo-theory` and `simcoon-theory` skills of
those repositories.

## Build and test

Full recipes, environments and known traps:
`.agents/skills/microgen-code/references/build-and-test.md`.

- microgen is an editable install in `base` (the only local env with OCP, for the `[cad]`
  tests) and in `3mah` (no CAD). Never install new dependencies in either.
- In `3mah`, `tests/conftest.py` turns missing OCP into skips: a green run there says
  nothing about the CAD path.
- One file: `python -m pytest tests/test_<one>.py -x -q`. CI: `python -m pytest -n auto -q`.
- Do not launch the full suite, heavy tests or examples unasked: propose the command.
  Run anything graphical off-screen (`pyvista.OFF_SCREEN = True`).
- Before handing over: `pre-commit run --files $(git diff --name-only)`.

## Documentation conventions

- Sphinx field-list docstrings (`:param x:`, `:return:`, `:raises:`) are the contract of
  every public class, method and function.
- Math is LaTeX (`:math:`, `.. math::`), never raw Unicode Greek letters or exponents.
- User-facing changes are logged in `CHANGELOG.md` (Keep a Changelog).

## Git

- Never commit without asking. Never push, and never create, comment on, edit, merge or
  close a pull request: the maintainer does it.
- No AI attribution anywhere (no `Co-Authored-By` line for an AI, no "Generated with…").
- `.claude/settings.local.json` and other local agent state are not versioned.
