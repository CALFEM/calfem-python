# Migrating from 3.x to 4.0

CALFEM for Python 4.0 removes modules that duplicated other parts of the
library and makes the element functions more consistent. This page lists what
changed and what to do in existing scripts.

To keep running an old script unchanged, install the 3.6 version:

```bash
pip install "calfem-python<4"
```

## Python and package versions

Version 4.0 needs Python 3.10 or later, NumPy 1.24, SciPy 1.9, Matplotlib 3.8.1 and
Gmsh 4.12 or later. Optional packages can be installed in groups, see
[Installation](installation.md). The earlier names, such as
`calfem-python[plotly]`, still work.

## Removed modules

| Removed | Use instead |
| --- | --- |
| `calfem.core_compat` | `calfem.core` |
| `calfem.vis_visvis` | `calfem.vis` (Matplotlib) or `calfem.vis_plotly` |
| `calfem.vis_vtk` | `calfem.vis_vedo`, where `draw_mesh` also needs `dofs_per_node` and is followed by `show_and_wait()` |
| `calfem.solver` | An explicit element loop, see below |
| `calfem.matrix_compat` | NumPy arrays, see below |
| `calfem.intvis` | Sliders in a notebook, see [Parameter Studies](parameter_studies.md) |

The `visvis` extra (`pip install calfem-python[visvis]`) is also removed.

## From core_compat to core

### Matrices are NumPy arrays

Functions in `core_compat` returned a matrix type where `*` was the matrix
product. `calfem.core` returns NumPy arrays, where `*` multiplies element by
element. **Old expressions may run without an error and give wrong results.**

| `core_compat` | `core` |
| --- | --- |
| `A*B` | `A @ B` |
| `A.T*B*A` | `A.T @ B @ A` |
| `A.I` | `np.linalg.inv(A)` |

### Renamed functions

| `core_compat` | `core` |
| --- | --- |
| `bar2g` | `bar2ge` |
| `beam2d` | `beam2de` |
| `beam2g` | `beam2gxe` |
| `beam2t` | `beam2te` |
| `beam2w` | `beam2we` |

`beam2gxe` uses the same exact solution as the old `beam2g`. The similarly named
`beam2ge` uses a linearised geometric stiffness and gives different values.

### Changed arguments

| Function | Change |
| --- | --- |
| `bar1e` | `bar1e(ep)` is now `bar1e(ex, ep, eq=None)` |
| `bar1s` | `bar1s(ep, ed)` is now `bar1s(ex, ep, ed, eq=None, nep=None)` |
| `beam2gs` | Argument `N` is now named `QX` |
| `beam3s` | Argument `n` is now named `nep` |

For a spring with stiffness `k`, use `spring1e(k)` and `spring1s(k, ed)`.

## Matrices in core are NumPy arrays

`hooke`, `flw2te`, `plani4e` and `platre` in `calfem.core` also returned a matrix
type in 3.x. They now return NumPy arrays, like all other functions. **Check
scripts that use `*` with `D` from `hooke` or with these stiffness matrices.**
For example, `D*et` must be written `D @ et`. The table above shows the other
changes.

With NumPy 2, importing calfem 3.x also replaced `np.matrix` in the whole program
with its own class. Version 4.0 does not change NumPy. `np.matrix` in your own
scripts is NumPy's class again, and `np.mat`, which NumPy 2 has removed, is not
available. Use `np.array` instead of both. NumPy itself advises against `np.matrix`
and may remove it in the future.

Two results changed at the same time:

- `platre` returns `fe` with shape (12, 1) also when the load is a number. It was
  (1, 12).
- `flw2te` with the load 0 returns `Ke, fe`. It returned only `Ke`.

## Changed return values

| Function | 3.x | 4.0 |
| --- | --- | --- |
| `soli8s` | `et, es, eci` | `es, et, eci` |
| `plani4e` without load | `Ke, fe` | `Ke` |
| `planqs` | `es`, `et` with shape (3,) or (4,) | shape (1, 3) or (1, 4) |
| `flw2qs` | `es`, `et` with shape (2,) | shape (1, 2) |
| `plani4s` | `es, et` | `es, et, eci`, where `eci` has the Gauss point coordinates |
| `plante` with load | `fe` with shape (1, 6) | shape (6, 1) |
| `plantf` for plane stress | shape (6,) | shape (6, 1), as for plane strain |

**Check every script that uses `soli8s`.** `et, es, eci = soli8s(...)` runs
without an error, but `et` now holds the stresses and `es` the strains. The new
order is the same as in MATLAB CALFEM and in the other stress functions.

**Check scripts that calculate with `fe` from `plante` or `plantf`.** Adding
arrays with the shapes (6,) and (6, 1) gives a (6, 6) matrix without an error.
Remove `.T` or `reshape` that was used to get a column. `assem` accepts `fe` as a
column, a row or with one dimension, as before.

The other changes normally give an error in old scripts:

- Change `Ke, fe = plani4e(ex, ey, ep, D)` to `Ke = plani4e(ex, ey, ep, D)`.
- Change `es[0]`, `es[1]`, `es[2]` from `planqs` and `flw2qs` to `es[0, 0]`,
  `es[0, 1]`, `es[0, 2]`.
- Change `es, et = plani4s(...)` to `es, et, eci = plani4s(...)`.

## Changed output from the mesh generator

- `elementmarkers` is an array instead of a list, so `edof[elementmarkers == 7]` works.
  Replace list methods, for example `elementmarkers.index(7)` with
  `np.flatnonzero(elementmarkers == 7)[0]`.
- The dofs in `bdofs` are sorted.
- An element type that does not fit the geometry, such as hexahedra in 2D, raises a
  `ValueError` instead of giving an empty mesh.

Meshes with quads (`el_type` 3 and 16) could have holes in version 3.6.16 and earlier.
Such a geometry now gets a new mesh without holes. Other meshes are the same as before.

## The Gmsh program is not used

The mesh generator always uses the Python module for Gmsh. `gmsh_exec_path` and
`additional_options` had no effect in 3.6 unless `use_gmsh_module` was set to `False`. They now
give a warning, and `use_gmsh_module` is removed. Set options for Gmsh like this instead:

```python
mesh.gmsh_options["Mesh.Smoothing"] = 5
```

If a script has opened Gmsh with `gmsh.initialize()`, `create()` now leaves it open, with the
same model and options as before. Earlier, it was closed. With `mesh.initialize_gmsh = False`
the new mesh stays in Gmsh as the current model, as before.

## Several points and lines in a geometry

- `Geometry.addPoints` is also named `add_points`, and accepts lists. `markers`, `ids` and
  `elSizes` were ignored in 3.6 and are now used. The method was also named `points`, but
  `g.points` has always been the dictionary with the points.
- `Geometry.splines` accepts lists. As before, a third value in a row is the marker of the line.

## The geometry editor

- `edit_geometry` always returns two values, `None, {}` if the window is empty. The window stays
  open if the geometry has an error, such as lines that cross.
- Regions keep their markers. In 3.6 they were numbered from 0. **Check scripts that use the
  markers of regions from the editor.**
- Curves that are not straight lines give a `ValueError`. In 3.6.18 and earlier an arc became a
  straight line without a message.
- **Save Mesh** saves the mesh. It used to save the geometry.

See [Geometry Editor](geometry_editor.md).

## Changed input to element functions

- The load in `soli8e` is named `eq`, as in the other functions. Change
  `soli8e(..., eqp=b)` to `soli8e(..., eq=b)`.
- All element functions accept lists as well as arrays. A load with one value can
  be a number, `eq=5.0`, or a list, `eq=[5.0]`. The same applies to `ep` when it
  has one value, such as the thickness in `flw2te`.
- Bars and beams with a one-value load raise a `ValueError` if `eq` has more
  values. Most of them used the first value and ignored the rest.
- An invalid `ptype` or number of integration points `ir`, or a wrong number of
  values in `ep` for `beam2de` and `beam2ds`, raises a `ValueError`. Several
  functions used to print a message and return `None`.
- The isoparametric elements (`flw2i4`, `flw2i8`, `flw3i8`, `plani4` and `soli8`)
  raise a `ValueError` if the nodes are numbered clockwise or the element is too
  distorted (`detJ` is not positive). They used to write a message and return a
  matrix with the wrong sign. Number the nodes counterclockwise. In 3D, start with
  the bottom face and continue with the top face. Meshes from `calfem.mesh` already
  follow this order.
- The triangles and the quads made of triangles (`flw2te`, `flw2q`, `plante`, `plantf`
  and `planq`) raise a `ValueError` for clockwise nodes in the same way. `plants` and
  `flw2ts` do not use the area and give the right result for both directions.
- `platre` raises a `ValueError` if the element is not a rectangle with sides parallel
  to the axes, if the nodes are not numbered counterclockwise from the lower left
  corner, or if `D13` or `D23` is not zero. It used to return a wrong matrix.
- `eq` in `plante` must have exactly two values. More values used to be ignored.
- `ep` must have exactly two values, `[t, ir]`, in `flw2i4` and `flw2i8`, and three,
  `[ptype, t, ir]`, in `plani4`. More values used to be ignored.
- `beam2de` no longer prints its input.

## Loads along an edge

The new function `apply_edge_load` integrates an evenly distributed load along a boundary,
see the [mesh guide](mesh_guide.md#loads-along-an-edge). `apply_force_total` is unchanged,
but it gives the nodes at the ends too much. To get a better result, change

```python
cfu.apply_force_total(bdofs, f, top_id, -10e5, dimension=2)
```

to this, where `length` is the length of the boundary:

```python
cfu.apply_edge_load(edof, coords, dofs, bdofs, f, top_id, [0, -10e5/length])
```

`apply_traction_linear_element` now also works for elements with 8 nodes and for heat flow,
and ignores marked points on the line. It raises a `ValueError` if it can not apply the load.
It used to print a message, and the calculation continued without the load. **Check scripts
that printed "Wrong element type".**

`apply_force_node` added the force to the next dof in version 3.6.17 and earlier. It now uses
the dofs of the node. **Remove any correction for this from your scripts,** such as `dofs - 1`
in the call.

## One or several elements in plants and flw2ts

`plants` and `flw2ts` in `calfem.core` now use the shape of `ex` to decide if the
input is one element, `[x1, x2, x3]`, or several, with one row per element. The
result always has one row per element.

- `flw2ts` for one element returns shape (1, 2) instead of (2,). Change `es[0]`
  to `es[0, 0]`.
- One element with several rows in `ed` raises a `ValueError`. `plants` used to
  return zeros for all rows except the first. Call the function once for each
  solution instead.

## From vis_visvis to vis

`calfem.vis` has the drawing functions of `vis_visvis` under the same names. The
functions `visApp`, `showAndWaitNative` and `waitDisplayNative` have no
replacement; use `show_and_wait`.

To show a figure in a Qt window, use `figure_widget`:

```python
fig = cfv.figure()
layout.addWidget(cfv.figure_widget(fig))
```

`calfem.ui.app_instance` no longer takes the argument `useVisVis`. It returns the
running `QApplication`, or creates one, like `init_qt_app`.

## The same arguments in vis_mpl and vis_plotly

[Drawing Figures](visualisation.md) describes the three modules and when to use them.

A script for `calfem.vis_mpl` can now be used with `calfem.vis_plotly` by changing the import:

```python
import calfem.vis_plotly as cfv     # instead of calfem.vis_mpl
```

In both modules, the functions that draw values take `cmap`, `clim` and `colorbar_title`. Use the
same `clim` to compare two figures:

```python
cfv.draw_element_values(von_mises, coords, edof, dofs_per_node, el_type,
                        cmap="viridis", clim=(0, 250), colorbar_title="MPa")
cfv.colorbar()
```

Changes in `vis_mpl`:

- **A mesh or geometry in 3D gives a `ValueError`.** It was drawn flat, seen from above. Use
  `vis_vedo` or `vis_plotly`. A mesh where all nodes have the same z can still be drawn.
- `figure(1)` makes figure 1 current if it exists. It always created a new figure.
- `text` uses `angle`, which was ignored.
- `draw_displacements` uses `color`, which was ignored.
- `draw_elements` and `draw_node_circles` no longer remove the title of the figure.
- `colorbar()` is for the values that were drawn last. After contours or shaded nodal values it
  could be for older values.
- Values must have one value for each element or node, and `edof` must agree with
  `dofs_per_node`. Otherwise there is a `ValueError`.
- `topo_to_tri` raises `ValueError` for elements that it can not divide, instead of writing a
  message and returning `None`.

Changes in `vis_plotly`:

- **`draw_nodal_values` has the same arguments as in `vis_mpl`**: `dofs_per_node` and `el_type` come
  after `edof`. It draws smooth colors and the mesh. Use `draw_nodal_values_contourf` for contours
  and `levels`.
- `colorscale` is now called `cmap`. The old name still works.
- `text` is placed with its lower left corner at the position, not its middle.
- Only the outside of a solid is drawn, which makes the figures much smaller.
- New functions: `draw_node_numbers`, `draw_dof_numbers`, `draw_element_numbers`,
  `draw_boundary_markers`, `draw_element_markers`, `elval2` and `show_grid`. The numbers, markers and
  `draw_nodal_values` also work in 3D.
- With the environment variable `CFV_NO_BLOCK` the figures are written, but not opened in the web
  browser.

In both modules `dofs_per_node` and `el_type` can be left out for nodal values, if there is one dof in
each node. For several dofs in each node, give `dofs_per_node` to the contour functions as well.

`vis_plotly` does not have `subplot`, `gca` and `plt`, which belong to Matplotlib. Import Matplotlib in
scripts that need it.

In a notebook, a figure that is last in a cell is shown by the notebook. `show()` no longer shows it
again, unless it has changed. In a notebook `show()` returns `None` instead of an empty list.

## Assembly

`assem` stops with a `ValueError` for mistakes that earlier gave a wrong result without an error:

| Mistake | In 3.x |
| --- | --- |
| Dof 0 in `edof` | The element was added to the last dof |
| `Ke` or `fe` does not have the size given by `edof` | Some numbers were added several times |
| `K` or `f` has integers, such as `np.zeros((3, 3), dtype=int)` | The decimals were lost |
| `fe` without `f` | The load was ignored |

A dof that is larger than `K` and an `f` that does not have one column also give a `ValueError`.

- `edof`, `Ke`, `f` and `K` can be lists.
- If a dof occurs twice in an element, both values are added. With a NumPy array only the last one
  was added.
- `K` can be a sparse matrix also when there are element loads.

## Solving the equations

`solveq` and `spsolveq` now stop with a message that names the dof if something is wrong:

- **If the structure can move without resistance**, for example because too few dofs are prescribed,
  they raise `numpy.linalg.LinAlgError` and tell which dofs can move. Before, the result
  was often very large numbers, or `nan` from `spsolveq`.
- If `bc` has dof 0, a dof that is not in `K`, or the same dof twice with different values, they
  raise `ValueError`.

The first check takes time. Skip it with `check=False` if a large system is solved many times and the
structure is known to be held:

```python
a, r = cfc.spsolveq(K, f, bc, bc_val, check=False)
```

`bc` can now be a list, and `f` can have one dimension. If a dof was given twice with the same value, and the value
was not 0, the result was wrong. This is corrected.

`spsolveq` needs a sparse `K`, and `solveq` one that is not sparse.

## Messages for wrong input

`extract_ed`, `coordxtr`, `eigen`, `statcon` and `hooke` now stop with a `ValueError` that tells what is
wrong. These gave wrong numbers before, without an error:

- Dof 0 in `edof` or `b`, which was taken as the last dof.
- Poisson's ratio in percent in `hooke`.
- An `edof` that does not fit `dofs` in `coordxtr`, which only printed a warning. If the elements use fewer dofs than the
  nodes have, such as bars in a model with beams, give the number of nodes: `coordxtr(edof, coords, dofs, 2)`.

Lists can be used as well as arrays.

The element functions tell which argument is wrong, for example `ep must have 3 values, E, A, I, but has 2`.
They also stop if both nodes in a bar or beam have the same coordinates, or if `eo` is parallel to a `beam3e`.
Before, the result was `nan`.

## Display of matrices, tables and meshes

- `disp_array` shows only the first and last 25 rows of a table with more than 100 rows. Use
  `max_rows=None` to show all.
- `disp_array` raises a `ValueError` for a sparse matrix and for an array without rows and columns.
  Before, the error came from the package `tabulate`.

New functions, in notebooks and scripts:

```python
cfu.disp_matrix(Ke, dofs=edof[2])                # where Ke is added in K
cfu.disp_matrix(K, mark=edof[2])                 # the numbers that element 3 is added to
cfu.disp_matrix(K, f=f, bc=bc)                   # prescribed dofs are gray in a notebook
cfu.disp_array(np.hstack((a, f, r)), ["a", "f", "r"], number="dof")
cfu.disp_mesh(coords, edof, dofs, bdofs, element_markers)
cfv.draw_matrix(K)                               # where a large matrix is not zero
```

[Assembly Step by Step](assembly.md) shows how they are used in the element loop.

A `Geometry` or a `GmshMesh` that is last in a cell is described in one line.

## Solids in vis_vedo

`calfem.vis_vedo` needs vedo 2025.5.3 or later. Existing scripts still work, but some figures
change:

- **One value for each node was drawn at the wrong nodes** in `draw_displaced_mesh` and
  `animation` for solids (element types 3 and 4). This is corrected. Values for each element,
  and values for the nodes of each element, were right.
- `offset` no longer changes the coordinates in the script. It is now also used for displaced
  solids.
- The vectors from `elflux` and `elprinc` are scaled with the largest absolute value. The length
  was wrong if all values were negative.

`vis_vedo` now also has functions for solids with the same arguments as in `vis_mpl`, for
tetrahedra with 4 nodes and hexahedra with 8 nodes. `draw_section` and `draw_isosurfaces` show
the inside of the solid:

```python
cfv.draw_mesh(coords, edof, dofs_per_node, el_type)
cfv.draw_section(T, coords, edof, dofs_per_node, el_type, point=[0, 0.5, 0], normal=[0, -1, 0])
```

`draw_mesh(edof, coord, dof, element_type)` can still be used. Note that the two orders have
different element types: a hexahedron is `el_type=5`, as in Gmsh, but `element_type=4`.
`examples/exv6.py` shows the functions.

## From solver to an element loop

`Plan2DSolver` and `Flow2DSolver` hid the assembly. Write the steps out:

```python
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
    Ke = cfc.planqe(elx, ely, ep, D)
    cfc.assem(eltopo, K, Ke)

bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, left_id, 0.0)
cfu.apply_force_total(mesh.bdofs, f, top_id, -10e5, dimension=2)

a, r = cfc.spsolveq(K, f, bc, bc_val)
ed = cfc.extract_eldisp(mesh.edof, a)
```

`examples/exm_qt_app.py` shows the complete program, including the element
stresses.
