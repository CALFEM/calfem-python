# Drawing Figures

CALFEM for Python has three modules that draw geometries, meshes and results. They are always
imported as `cfv`, so the rest of the script does not show which one is used.

| Module | Use it for | Shows the figure in | Install |
| --- | --- | --- | --- |
| `calfem.vis_mpl` | Problems in 2D, and figures for reports | A window, or the notebook | Included |
| `calfem.vis_plotly` | The same figures in a notebook, with zoom and values under the mouse pointer | The notebook, or the web browser | `pip install "calfem-python[notebook]"` |
| `calfem.vis_vedo` | Problems in 3D, where you need to see inside a solid | A window | `pip install "calfem-python[3d]"` |

Start with `vis_mpl` if you are not sure. `calfem.vis` is another name for it.

## A problem in 2D

The mesh here is a rectangle with 8 elements. `T` has one value for each node. In your own script it
is the solution from `solveq`.

``` Python
import numpy as np
import calfem.core as cfc
import calfem.structured as cfst
import calfem.vis_mpl as cfv

coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh([0, 1, 2, 3, 4], [0, 1, 2])
ex, ey = cfc.coordxtr(edof, coords, dofs)
T = 20 + 10*coords[:, 0]*coords[:, 1]

cfv.figure()
cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3, title="Mesh")
cfv.draw_element_numbers(ex, ey)
cfv.draw_boundary_markers(bdofs, coords, dofs)

cfv.figure()
cfv.draw_nodal_values(T, coords, edof, dofs_per_node=1, el_type=3, title="Temperature",
                      colorbar_title="T")
cfv.colorbar()

cfv.show_and_wait()
```

![The mesh with element numbers and boundary markers, and the temperature](images/visualisation_2d.png)

`show_and_wait` shows all figures, and is the last line in the script.

### The same script with Plotly

Change one line to get interactive figures:

``` Python
import calfem.vis_plotly as cfv
```

`vis_plotly` has the same functions as `vis_mpl`, with the same arguments. In a notebook the figures
are shown below the cell. A script opens them in the web browser.

A few functions belong to Matplotlib and are only in `vis_mpl`, such as `subplot` and `gca`. To draw a
curve, for example a displacement as a function of time, import Matplotlib itself with
`import matplotlib.pyplot as plt`.

## Colors

The functions that start with `draw_` and draw values have these arguments, also in 3D:

| Argument | Meaning |
| --- | --- |
| `cmap` | The colors, for example `"viridis"` or `"coolwarm"` |
| `clim` | The values for the first and last color |
| `colorbar_title` | The title of the colorbar, for example the unit |

The colors normally go from the smallest to the largest value in the figure. **Use the same `clim` to
compare two figures**, for example two meshes for the same problem. Otherwise the same color can
mean different values.

``` Python
cfv.figure()
cfv.draw_nodal_values(T, coords, edof, dofs_per_node=1, el_type=3, clim=(0, 100))
cfv.colorbar()
```

`vis_mpl` draws the colorbar when you call `colorbar()`. The other modules always draw it.

## The stiffness matrix

`draw_matrix` shows where a matrix has values that are not zero, with the dof numbers on the axes. For a
matrix with at most 20 rows, `disp_matrix` in `calfem.utils` shows the numbers:

``` Python
import calfem.utils as cfu

K = np.zeros((dofs.size, dofs.size))
for eldof, elx, ely in zip(edof, ex, ey):
    Ke = cfc.flw2qe(elx, ely, [1], np.eye(2))
    K = cfc.assem(eldof, K, Ke)

cfu.disp_matrix(Ke, dofs=edof[-1])

cfv.figure()
cfv.draw_matrix(K)
```

With `dofs`, the element matrix shows where its values are added in `K`. With `mark=edof[-1]`, both
functions mark the values in `K` that the element is added to, see
[Assembly Step by Step](assembly.md).

## A problem in 3D

`vis_mpl` only draws in 2D, and gives an error if the nodes have different z. Use `vis_vedo`.
`draw_section` cuts the solid with a plane and removes the part that `normal` points to:

``` Python
import calfem.structured as cfst
import calfem.vis_vedo as cfv

x = [0, 0.5, 1, 1.5, 2, 2.5, 3]
y = z = [0, 0.5, 1, 1.5, 2]
coords, edof, dofs, bdofs, element_markers = cfst.box_mesh(x, y, z)
T = 20 + 10*coords[:, 0]*coords[:, 1]*coords[:, 2]

cfv.figure(1)
cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=5, title="Mesh")
cfv.draw_boundary_markers(bdofs, coords, dofs)

cfv.figure(2)
cfv.draw_section(T, coords, edof, dofs_per_node=1, el_type=5, point=[0, 1, 0],
                 normal=[0, -1, 0], title="Section", colorbar_title="T")

cfv.show_and_wait()
```

![A solid with boundary markers, and a section through it](images/visualisation_3d.png)

`draw_isosurfaces` draws surfaces with the same value. `examples/exv6.py` is a complete problem with a
mesh of tetrahedra. `vis_vedo` also draws bars, beams and plates in 3D, see `examples/exv1.py` to
`examples/exv5.py`.

`vis_plotly` can also draw solids, which is useful in a notebook. It shows the outside, but has no
sections.

## Functions

| Function | `vis_mpl` | `vis_plotly` | `vis_vedo` |
| --- | --- | --- | --- |
| `draw_geometry` | 2D | 2D and 3D | Other arguments |
| `draw_mesh`, `draw_displacements` | 2D | 2D and 3D | Solids |
| `draw_element_values`, `draw_nodal_values` | 2D | 2D and 3D | Solids |
| `draw_node_numbers`, `draw_element_numbers` | 2D | 2D and 3D | Solids |
| `draw_boundary_markers`, `draw_element_markers` | 2D | 2D and 3D | Solids |
| `draw_dof_numbers` | 2D | 2D and 3D | |
| `draw_nodal_values_contour`, `draw_nodal_values_contourf` | 2D | 2D | |
| `draw_element_flux` | 2D | 2D | |
| `draw_matrix` | Yes | Yes | |
| `eldraw2`, `eldisp2`, `secforce2`, `eliso2` and other functions from MATLAB CALFEM | 2D | 2D | |
| `draw_section`, `draw_isosurfaces` | | | Solids |

For elements in 3D, the functions with `ex` and `ey` also need the z-coordinates. In `vis_vedo` they come
after `ey`, as in `draw_element_numbers(ex, ey, ez)`. In `vis_plotly` they are given by name, as in
`draw_element_numbers(ex, ey, ez=ez)`.
