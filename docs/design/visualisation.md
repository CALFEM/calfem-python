# One interface for visualisation (track 3.1)

Decided in December 2026. Steps 1 to 7 under Work are implemented. Removing `vis_vtk` and the page
in the documentation remain.

This is a working document for developers and is not part of the published
documentation.

The three modules have different purposes, and none of them replaces another:

- `vis_mpl` draws 2D problems, and is the default.
- `vis_plotly` draws the same figures, interactive in notebooks. It can also show a 3D result.
- `vis_vedo` is the module for 3D problems, where the inside of a solid must be seen.

## What exists

| Module | Lines | Runs in | Contents |
| --- | --- | --- | --- |
| `vis_mpl` (= `vis`) | 3146 | Scripts, notebooks, JupyterLite | 2D |
| `vis_plotly` | 1888 | Scripts (web browser), notebooks | 2D and 3D, interactive |
| `vis_vedo` | 1739 | Scripts with a window | 3D, also beams, animation and VTK files |
| `vis_vtk` | 68 | Scripts with a window | One function, `draw_mesh` for 3D |

`vis_plotly` was written with the same names and arguments as `vis_mpl`. The student changes one
line to get an interactive figure:

```python
import calfem.vis_plotly as cfv     # instead of calfem.vis_mpl
```

## How far this went before the changes

### Matplotlib and Plotly

The 28 examples that draw with Matplotlib were run with `vis_plotly` instead, without any other
change. 22 ran. Calls to functions that Plotly does not have were skipped and noted:

| Problem | Examples |
| --- | --- |
| Node, dof and element numbers and markers (2.3) do not exist | 5, which otherwise work |
| The script uses Matplotlib itself, as `cfv.plt.plot(...)` | 3 |
| `colorbar(orientation="vertical")` gives an error | 1 |
| `text(..., rotation=...)` gives an error | 1 |
| `subplot` and `camera3d` do not exist | 1 |

The same calls were also compared in both modules. Meshes, displacements, element values and
fluxes cover the same area and have the same automatic scale. The differences are in the arguments:

| | `vis_mpl` | `vis_plotly` |
| --- | --- | --- |
| Colour map | Only `cmap` in `draw_element_flux` | `colorscale`, but `cmap` in `draw_element_flux` |
| Limits of the colours | Can not be given | `clim` in `draw_element_values` |
| `draw_nodal_values` | Needs `dofs_per_node` and `el_type` | Does not need them |
| Lists instead of arrays | `TypeError` in `draw_mesh` | Works |

`clim` is needed to compare two figures, for example two meshes of the same problem.

### 3D

- **`vis_mpl` draws a 3D mesh flat, seen from above, without a message.** A box 2 x 1 x 5 looks like
  a rectangle 2 x 1.
- `vis_plotly` draws meshes, displacements and element values in 3D, but not nodal values.
- `vis_vedo` draws springs, bars, beams, plates and 8 node solids in 3D, and has animation,
  principal stresses, flux, diagrams along beams and export to VTK files. It needs a window.

### vis_vedo with the meshes in this library

As it was before step 5. Tested with vedo 2026.6 and meshes from `calfem.structured` and Gmsh.
There were no tests of the module.

| | Result |
| --- | --- |
| 8 node solids: mesh, displacements and element values | Works |
| 8 node solids: one value for each node | **Drawn at the wrong nodes, without a message**. Values given for the nodes of each element are right |
| Tetrahedra, the usual element for a general geometry in Gmsh | Not possible |
| The inside of a solid | Only by making the mesh transparent |
| Boundary markers, node and element numbers | Not possible, but nodes with loads and supports have colours, and a click shows the number |
| Order of the arguments | `edof, coord, dof, element_type`, and element type 4 is a solid. The other modules and Gmsh use 5 for the same element |
| Element values with shape `(nel,)` | An error about axes from NumPy |
| `offset` | **Changes the array `coord` in the script**, and is not used for displaced solids |
| `elflux`, `elprinc` | Wrong or infinite length when all values are negative |
| `render_nodes` for displaced solids, `animation` without `figure`, `export_vtk` to a new folder | An error, or no file |
| vedo 2023.4.6, the oldest version that was allowed | No displaced solids. `add_scalar_bar` also fails up to 2024.5.2, so 2025.5.3 is now the oldest version |
| `draw_mesh` with 2744 elements | 6 s, since each element is an object of its own |

### The code

Several calculations, such as scale factors, curved element sides and nodal displacements, exist
in both `vis_mpl` and `vis_plotly`. The results were the same in the cases that were compared, but
only a few tests keep it that way.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. The import chooses the module, and the modules have the same functions | Easy to understand. Mostly done. The student sees what is used | Two modules to keep equal, which a test must check |
| B. `cfv.use("plotly")` | One import. Can be changed in the script | Hidden state. The documentation of a function depends on it |
| C. Drawing functions once, on top of a small module for each backend | No duplicates | Rewrites 5000 lines that work. Harder to read, and each backend can do less |

## Prototype

The missing functions were tested for Plotly:

- Node numbers, element numbers and boundary markers, in 2D and 3D. The checks of the input in
  `vis_mpl` can be used as they are. Each function is 5 to 10 lines.
- Nodal values in 3D, about 10 lines.
- Only the outside of a 3D mesh is drawn. `draw_mesh` and `draw_element_values` draw all faces
  inside the mesh as well, which can not be seen but makes notebooks large:

| Hexahedra | `draw_mesh` | `draw_element_values` | Nodal values, only the outside |
| --- | --- | --- | --- |
| 64 | 0.05 MB | 0.06 MB | 0.01 MB |
| 1728 | 0.9 MB | 1.2 MB | 0.1 MB |
| 13824 | 7.0 MB | 8.7 MB | 0.9 MB |

The labels of the markers need a background and a better place, above all in 3D, where some of them
are inside the mesh.

The same was tested for `vis_vedo`: boundary markers, element values, a section through the solid,
and surfaces with equal value. The figure shows the result, from `examples/exv6.py`.

![Mesh, temperature, section and surfaces with the same temperature](images/visualisation_vedo.png)

The mesh is one object (`UnstructuredGrid`) instead of one for each element. 13824 hexahedra then
take about a second. Tetrahedra and hexahedra use the same code. The figure was made without a window, so
the functions can be tested on GitHub.

## Decisions

All suggestions were accepted.

1. **How is the module chosen?** Suggestion: A, with the import as today.
2. **What must be the same?** Suggestion: all functions that draw, and `figure`, `title`, `text`,
   `axis`, `colorbar`, `show_and_wait` and `close`. Same names, same order of the arguments and same
   defaults for the drawing. A module can have more arguments, last and with a default. A test
   compares the modules and runs the examples with both.
3. **Names for colours?** Suggestion: `cmap`, `clim` and `colorbar_title` in both modules, for
   element values, nodal values and flux. `colorscale` still works in Plotly.
4. **3D in Matplotlib?** Suggestion: a `ValueError` that names `vis_vedo` and `vis_plotly`, if the nodes do not
   have the same z. A flat picture is wrong. Matplotlib's own 3D is slow and can draw faces in
   the wrong order.
5. **Which module is for 3D?** Suggestion: `vis_vedo` is the module for 3D, and gets the new
   functions there. `vis_plotly` keeps the 3D it has, for notebooks, and gets nodal values and only
   the outside of the mesh, but no sections.
6. **Common functions in `vis_vedo`?** Suggestion: yes, for solids: `draw_mesh`,
   `draw_displacements`, `draw_element_values`, `draw_nodal_values`, `draw_node_numbers`,
   `draw_element_numbers`, `draw_boundary_markers` and `draw_element_markers`, for 4 node tetrahedra
   and 8 node hexahedra, with the arguments of the other modules.
   Only `draw_mesh` exists today. Its third argument is the array `dof` in the old order and the
   number `dofs_per_node` in the new, so both can be used and **old scripts still work**.
7. **New functions for 3D in `vis_vedo`?** Suggestion: a section and surfaces with equal value:
   `draw_section(values, coords, edof, dofs_per_node, el_type, point, normal)` and
   `draw_isosurfaces(values, coords, edof, dofs_per_node, el_type, levels)`.
   Later, if a course needs it: stress along a line, streamlines, and 10 and 20 node elements.
8. **What happens to the existing functions in `vis_vedo`?** Suggestion: beams, bars, plates,
   animation, principal stresses and diagrams keep their arguments. `offset` no longer changes the
   array in the script, and element values can have shape `(nel,)`.
9. **`vis_vtk`?** Suggestion: remove it in 4.0. `vis_vedo.draw_mesh` does the same. Three
   examples are changed.
10. **The duplicated calculations?** Suggestion: move them to one module, `calfem._vis_common`,
   only where the results are the same. The drawing code is not rewritten.
11. **`subplot`?** Suggestion: not in Plotly. `subplot` and `gca` belong to Matplotlib, and scripts
   that need them import Matplotlib. The three examples with `cfv.plt` do that too.

## Work

In this order. Steps 1 to 7 are finished:

1. The test that compares `vis_mpl` and `vis_plotly`, with a list of the known differences. The list
   gets shorter with every step.
2. Common arguments, and the errors in `text`, `colorbar`, `draw_mesh` with lists and
   `draw_nodal_values`.
3. Move the calculations to `calfem._vis_common`.
4. Numbers and markers in `vis_plotly`. Nodal values in 3D, and only the outside of the mesh. The error
   for 3D in `vis_mpl`.
5. `vis_vedo`: tests of what exists, without a window. Correct `offset` and element values.
6. `vis_vedo`: the common functions for solids.
7. `vis_vedo`: sections and surfaces with equal value, with an example of a solid from Gmsh.
8. Remove `vis_vtk` and change its examples to `vis_vedo`.
9. A page in the documentation about choosing a module, and `migration_4.md`.

Steps 5 to 7 do not depend on steps 1 to 4.

## How it was done in vis_mpl and vis_plotly

- `tests/test_vis_common.py` compares the names and arguments of all functions, and what is drawn.
  The remaining differences are listed first in the file: functions that belong to Matplotlib,
  the unit of `arrow_width` and the default `fig_size`.
- `tests/test_vis_examples.py` runs 18 examples with `vis_plotly` instead of `vis_mpl`. Examples that
  write files, open Qt windows or draw with Matplotlib themselves are not run.
- `cmap` in Plotly takes names from both Plotly and Matplotlib, so `"coolwarm"` gives the same colors.
- `colorbar_title` in `vis_mpl` is kept until `colorbar()` draws the colorbar. Plotly always draws it.
- `draw_nodal_values` in Plotly got the arguments of `vis_mpl`, since they agree with `vis_vedo`
  and all other functions that draw a mesh.
- With `clim` and a number of levels, the contour levels are evenly spaced between the limits.
- `vis_plotly` takes `ez` last in the functions for elements, so the order for 2D is the same as in
  `vis_mpl`.
- `calfem._vis_common` has the topology of the elements, the faces of solids, triangles, scale
  factors, curves in a geometry, and the points and labels for boundaries and regions.

## How it was done in vis_vedo

- The functions for solids are together at the end of the module. `draw_mesh` sees which order is
  used from the third argument, and calls the old function for the old order.
- `draw_section` removes the part that the normal points to. The colours cover the values in the
  whole solid, so that sections can be compared.
- A figure has one colour bar, for the values that were drawn last.
- `filled=True` is the default in `draw_mesh`, unlike `vis_mpl`, since a solid is hard to read when
  the lines on the other side are seen.
- The functions for elements take `ex, ey, ez`.
- The cuts and surfaces use VTK directly. Older versions of vedo do not cut through elements, and
  also draw faces inside the solid, and `isosurface` in vedo 2026.6 only draws the first level.
- With `CFV_NO_BLOCK` figures are drawn without a window. The tests that draw are
  skipped if VTK can not draw on the computer, as on GitHub's Windows computers without OpenGL.
- The calculations that the modules share are in `calfem._vis_common`.

JupyterLite and Colab have not been tested. That is done in 3.5.

Not included: how figures and meshes are shown in notebooks (3.2) and sliders (3.3).
