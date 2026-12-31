# CALFEM for Python 4.0 roadmap

Target: release 4.0 in August 2027, before the autumn courses. AI support
follows as 4.1.

This file tracks status. Update it in the same change as the work it describes.

## The transparency test

CALFEM is a tool for teaching the finite element method. A feature belongs here
only if a student who uses it can still see and write down K, f, a, r and the
element loop.

- Features may produce input to the explicit workflow (coords, edof, dofs, bc)
  or use its output (a, ed, es). They may not hide the steps between.
- A convenience layer must be able to show the CALFEM code it stands for.

## Branches

- `develop` is the 4.0 line.
- `maint/3.6` holds bug fixes for the 3.6 releases used in current courses.
  Merge or cherry-pick fixes forward to `develop`.
- `master` holds released versions.

## Schedule

| Period | Work | Release |
| --- | --- | --- |
| Q1 2027 | Track 0 | 4.0.0a1 with migration guide |
| Q2 2027 | Tracks 1 and 2 | 4.0.0b1, tried by course assistants |
| Q3 2027 | Tracks 3, 4 and 5 | 4.0.0 in August |
| Q4 2027 | Track 6 | 4.1.0 |

## Track 0: Clean-up

- [x] 0.1 Remove the parallel APIs `core_compat` and `vis_visvis`.
      See the [migration guide](docs/docs/migration_4.md).
- [x] 0.2 Remove `solver`, which hid the element loop. The examples that used it
      now show the loop.
- [x] 0.3 One convention for arguments and return shapes in all element functions
  - [x] [Table of all element functions today](docs/design/element_functions.md)
  - [x] One or several elements in `plants` and `flw2ts`, decided by `ex`
  - [x] Arrays instead of `MatrixCompat` in all of `core`
  - [x] `soli8s` returns `(es, et, eci)`
  - [x] `plani4e` returns only `Ke` without a load
  - [x] `planqs` and `flw2qs` return one row per element
  - [x] `fe` is a column, `plani4s` returns `eci`, `soli8e` takes `eq`
  - [x] Lists and one-value loads accepted, `ValueError` for invalid input
  - [x] Tests for shapes, types and input (`tests/test_element_input.py`)
- [x] 0.4 A reference test against MATLAB CALFEM for every element
      (`tests/test_matlab_reference.py`)
- [x] 0.5 Packaging
  - [x] Python 3.10 or later, tested minimum versions. NumPy 1.24, because
        1.23 gives wrong results from `solve` and `inv` on some processors
  - [x] Groups of optional packages: `qt`, `notebook`, `3d`, `export`, `all`
  - [x] CI on Windows, macOS and Linux (`.github/workflows/tests.yml`)

## Track 1: Readable element library

- [x] 1.1 Element code that reads like the lecture notes (N, B, D, Gauss loop)
  - [x] Isoparametric elements, `ValueError` when `detJ` is not positive
  - [x] Triangles and quads made of triangles, `ValueError` for clockwise nodes
  - [x] Springs, bars and beams: names and layout
  - [x] `platre`: explain where the formula comes from (`tests/test_platre.py`)
- [x] 1.2 Docstrings with a tested example and a link to the function's page in the
      CALFEM manual. The theory is in the manual, not in the docstrings
  - [x] Pattern: `plante`
  - [x] Springs and bars
  - [x] Beams
  - [x] Flow elements
  - [x] Solid elements and `platre`
- [x] 1.3 [Public shape functions and Gauss points](docs/design/shape_functions.md) for
      own elements (`tests/test_shape_functions.py`). The Jacobian is one line that
      students write. The functions need a page in the CALFEM manual
- [x] 1.4 [Template and checker](docs/design/element_checker.md) for writing your own
      element (`examples/exs_own_element.py`, `calfem.check`)
- [ ] 1.5 New elements, only when a course needs them

## Track 2: Explicit meshing

- [x] 2.1 [The mesh arrays](docs/design/mesh_arrays.md) as the only output of a mesher
      (`tests/test_mesh.py`). Fixed quad meshes with holes, also on `maint/3.6`
- [x] 2.2 [Structured meshers](docs/design/structured_meshers.md) in pure Python
      (`calfem.structured`, `examples/exs_flw_ring.py`)
- [x] 2.3 [Plots of numbers and markers](docs/design/mesh_plots.md) for nodes, dofs, elements,
      regions and boundaries (`tests/test_mesh_plots.py`)
- [x] 2.4 [Loads along edges, Gmsh and mesh import](docs/design/edge_loads.md)
  - [x] `boundary_edof`, `edge2f` and `apply_edge_load` (`examples/exs_pipe_pressure.py`)
  - [x] Clean up after Gmsh, also after an error (`tests/test_gmsh_session.py`)
  - [x] `import_mesh` in `calfem.io`, with boundaries and materials. Fixed
        `export_vtk_stress` and `apply_force_node`, also on `maint/3.6`
- [x] 2.5 [The geometry editor](docs/design/geometry_editor.md) stays in the library. Corrected
      errors, also on `maint/3.6`, and added `Geometry.to_script` (`tests/test_editor.py`)

## Track 3: Notebooks

- [x] 3.1 [One visualisation interface](docs/design/visualisation.md). The import chooses
      the module: `vis_mpl` for 2D, `vis_plotly` for notebooks, `vis_vedo` for 3D
  - [x] `vis_vedo`: errors corrected, tests (`tests/test_vis_vedo.py`)
  - [x] `vis_vedo`: common functions for solids, sections and isosurfaces (`examples/exv6.py`)
  - [x] Same arguments in `vis_mpl` and `vis_plotly`, with a test that compares them
        (`tests/test_vis_common.py`, `tests/test_vis_examples.py`)
  - [x] Numbers, markers and 3D nodal values in `vis_plotly`. Error for 3D in `vis_mpl`
  - [x] Remove `vis_vtk`
  - [x] [Page about choosing a module](docs/docs/visualisation.md)
        (`tests/test_vis_guide.py`)
- [x] 3.2 [Rich display of meshes, results and matrices](docs/design/notebook_display.md)
  - [x] The display functions work with IPython 9, also on `maint/3.6`
        (`tests/test_notebook.py`)
  - [x] `disp_matrix`, `disp_mesh`, `draw_matrix`, and numbers in `disp_array`
        (`tests/test_display.py`)
- [x] 3.3 [Parameter studies with ipywidgets](docs/design/parameter_studies.md)
  (`docs/docs/parameter_studies.md`, `tests/test_parameter_studies.py`)
- [x] 3.4 [Step-through assembly](docs/design/assembly_steps.md): `mark` and `f` in `disp_matrix`,
  `mark` in `draw_matrix`, errors in `assem`, a page and a notebook
- [x] 3.5 [Course notebooks for JupyterLite and Colab](docs/design/course_notebooks.md): eight
  exercises that run in the browser, published on GitHub Pages (`docs/docs/exercises.md`)
  - [ ] Links to Colab, when 4.0 is on PyPI
- [x] 3.6 [Edit the geometry in a notebook](docs/design/geometry_widget.md): `GeometryEditor` in
  `calfem.widgets`, used as a slider (`tests/test_widgets.py`)

## Track 4: Diagnostics

- [ ] 4.1 [Specific error messages](docs/design/error_messages.md): the solvers,
  `extract_ed`, `coordxtr`, `eigen`, `statcon` and `hooke` are done (`tests/test_solveq.py`,
  `tests/test_messages.py`). The element functions, `apply_bc` and `apply_force` remain
- [ ] 4.2 `check_model`, in `calfem.check`
- [ ] 4.3 Trace mode for assembly and solving
- [ ] 4.4 Helpers for convergence studies

## Track 5: Documentation

- [ ] 5.1 API reference with formulas, and a guide for MATLAB users
- [ ] 5.2 Cross-reference to the course book
- [ ] 5.3 Contributor guide for new elements
- [ ] 5.4 Updated JOSS paper

## Track 6: AI support (4.1)

Optional, never a dependency of the core.

- [ ] 6.1 Machine-readable function schema (planned for 4.0)
- [ ] 6.2 MCP server that returns plain CALFEM scripts
- [ ] 6.3 Model description format that converts to and from a script
- [ ] 6.4 Tutor mode built on the diagnostics
- [ ] 6.5 Data generation and differentiable elements for FE and ML courses
- [ ] 6.6 Autograding hooks

## Open decisions

- Publish the removed modules as a `calfem-legacy` package? Until decided they
  are available in the 3.6 releases.
- Element functions: several rows of `ed` in `flw*i*s`, `QX` from `bar2gs` as a
  number, named tuples. See the [table](docs/design/element_functions.md).
- Which course tries the beta, and who reviews the element rewrites?
- AI policy in advanced courses: hints only, or full tool access?

## Known issues

None in this library. Found in MATLAB CALFEM by the reference test (0.4):

- `bar1s.m` always stops with an error: it sets `qx` but uses `qX`.
- `flw3i8s.m` returns x instead of z in the last column of `eci`:
  `[ex;ey;ex]` should be `[ex;ey;ez]`.
- `soli8e.m` and `soli8s.m` stop with an error for `ir=1`. Python supports it.
