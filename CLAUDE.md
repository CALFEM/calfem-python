# CALFEM for Python

A library for teaching the finite element method. `develop` is the 4.0 line.
Read [ROADMAP.md](ROADMAP.md) for plan, status and open decisions, and update it
when a step is finished.

## Design rule

A student must still be able to see and write K, f, a, r and the element loop.
Do not add functions that hide those steps. Prefer code that reads like the
lecture notes over short or fast code.

## Layout

- `src/calfem/core.py`: element, assembly and solver functions
- `src/calfem/check.py`: checks for elements that students write
- `src/calfem/geometry.py`, `mesh.py`: geometry definition and gmsh meshing
- `src/calfem/structured.py`: meshes of rectangles and boxes, without gmsh
- `src/calfem/utils.py`: boundary conditions, loads, tables, file helpers
- `src/calfem/io.py`: import and export of meshes
- `src/calfem/vis_mpl.py`: default visualisation; `vis.py` is an alias for it
- `src/calfem/vis_plotly.py`, `vis_vedo.py`: notebook and 3D visualisation.
  `_vis_common.py`: calculations that the visualisation modules share. `vis_plotly` has the
  same functions and arguments as `vis_mpl` (`tests/test_vis_common.py`)
- `src/calfem/widgets.py`, `geometry_editor.js`: `GeometryEditor`, to change a geometry in a notebook
- `src/calfem/editor*.py`: Qt geometry editor. `editor_resources.py` is generated
- `examples/`: `exs_` structural, `exm_` mesh, `exd_` dynamics, `exn_` nonlinear,
  `exv` visualisation
- `docs/docs/`: documentation, built with zensical (`zensical.toml`) by Read the Docs
- `docs/exercises/`: builds the JupyterLite site with `examples/exs_*.ipynb`, runs it in
  Chrome. `.github/workflows/exercises.yml` publishes it on GitHub Pages

## Conventions

- Dof numbers are 1-based; `edof` has one row per element.
- Element functions are named `<name><dim>e` (stiffness) and `<name><dim>s`
  (section forces, stresses) and take `ex, ey[, ez], ep, ...`.
- Return plain `ndarray`; write matrix products with `@`.
- `Ke` is (n, n) and `fe` (n, 1), returned only when `eq` is given. Stress functions
  return `es, et[, eci]` with one row per evaluation point.
- Accept lists as well as arrays. Raise `ValueError` that names the argument for
  invalid input. Full convention: `docs/design/element_functions.md`.
- New functions use snake_case. Existing camelCase aliases stay for old scripts.
- Breaking changes go in `docs/docs/migration_4.md`.

## Testing

Conda environment: `calfem-dev-latest`. From the repository root:

    python -m pytest tests/test_examples.py
    python -m pytest --ignore=tests/test_examples.py

GitHub runs both on Windows, macOS and Linux, with the oldest and newest versions
that `pyproject.toml` allows. The two parts are independent and can run at the same time. The first runs
examples and compares their output with `tests/example_outputs.py`. Regenerate
that file with `tests/gen_example_outputs.py` only after an intended change.

`tests/test_matlab_reference.py` compares every element function with values from
MATLAB CALFEM in `tests/matlab_reference.json`. A new element function needs a case
in `tests/gen_matlab_reference.py`, which needs MATLAB to run; the tests do not.

The tests use `src/`. Scripts started by hand use the installed `calfem` unless
`PYTHONPATH` points to `src` or the package is installed with `pip install -e .`.
Set `MPLBACKEND=Agg` and `CFV_NO_BLOCK=YES` to run examples without windows.

## Git

- Do not add Claude `Co-Authored-By` lines to commit messages.
- Fixes for 3.6 go on `maint/3.6` and are carried forward to `develop`.
