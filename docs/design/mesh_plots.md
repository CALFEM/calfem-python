# Plots of numbers and markers (track 2.3)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A student who has made a mesh wants to know: which node is this, which dofs does it have,
which boundary has marker 10? Today the answer is found by printing the arrays, since
`draw_mesh` only draws lines. The only numbers that can be drawn are the element numbers in
`eldraw2`.

With the numbers in a figure the student can compare `coords`, `dofs` and `edof` with the
mesh, and see that the boundary conditions are on the right side before solving.

## Functions

Five small functions in `calfem.vis_mpl`, which draw on top of a mesh that is already there.
The arguments show which mesh arrays the information comes from:

| Function | Draws |
| --- | --- |
| `draw_node_numbers(coords, nodes=None)` | A dot and the node number at each node |
| `draw_dof_numbers(coords, dofs, nodes=None)` | The dof numbers of each node, in blue below the node |
| `draw_element_numbers(ex, ey, elements=None)` | The element number in a circle, in the middle of the element. For bars a little closer to the first node, since crossing bars have the same middle |
| `draw_boundary_markers(bdofs, coords, dofs, markers=None)` | The nodes on each boundary in one colour, and a label with the marker |
| `draw_element_markers(ex, ey, element_markers)` | The elements of each region in one colour, and a label with the marker |

All have optional `font_size`, and the first three also `color`.

```python
cfv.figure()
cfv.draw_mesh(coords, edof, dofs_per_node, el_type)
cfv.draw_node_numbers(coords)
cfv.draw_dof_numbers(coords, dofs)
cfv.draw_element_numbers(ex, ey)
cfv.draw_boundary_markers(bdofs, coords, dofs)
```

The wall from the mesh guide, with two dofs per node:

![Two elements with node, dof and element numbers and two boundary markers](images/mesh_plot_numbers.png)

A mesh from Gmsh with boundary markers 10, 20, 40 and 50 and two regions, 1 and 2:

![Mesh with coloured boundary nodes and regions](images/mesh_plot_markers.png)

- The functions also work for bars and beams, where the arrays are written by hand.
- They work with number markers from Gmsh and names from `calfem.structured`.
- The label of a boundary is on the boundary, between two nodes near its middle. There it
  does not cover the title or a node number.
- A corner that belongs to two boundaries gets a dot with two colours.
- Marker 0 from Gmsh, the lines without a marker, is only drawn if it is asked for.
- There are eight colours. With more markers they are used again, and the label tells
  the markers apart.

## Large meshes

About 100 elements is the limit for a figure of normal size. Here are 81 elements, where
some of the numbers already cover each other:

![Mesh with 81 elements with all node and element numbers](images/mesh_plot_dense.png)

Two things help:

- **Zoom.** Numbers outside the axes are not drawn, so a part of a larger mesh is readable.
- **Choose.** `nodes` and `elements` take a list of numbers. Here only the nodes on boundary
  50, for a mesh with one dof per node, where the dof number is also the node number:

```python
cfv.draw_node_numbers(coords, nodes=bdofs[50])
```

Matplotlib is slow with text. Node and element numbers together:

| Elements | Time for the figure | After zooming in |
| --- | --- | --- |
| 100 | 0.7 s | 0.2 s |
| 900 | 6 s | 0.6 s |
| 3600 | 22 s | 1.4 s |

The times were measured with three runs at the same time and are approximate.

## Decisions

1. **Several functions, or options to `draw_mesh`?** Several functions. They
   work without `draw_mesh`, for example for a frame, and `draw_mesh` already has ten
   arguments.
2. **Colours for `element_markers`?** This is not in the roadmap. Yes, so that
   all five mesh arrays can be seen in a figure. A wrong material is then easy to find.
3. **What happens with a very large mesh?** A `ValueError` for more than 2000
   numbers in one call, with a message that says to use `nodes` or `elements`. The
   alternative is to draw them anyway, and the script seems to hang.
4. **Plotly and vedo?** Only Matplotlib now. The other two get the same functions
   in 3.1, where all backends get the same interface. Doing it now means doing it twice.
5. **3D meshes?** No, a `ValueError` that names `coords`. `vis_mpl` draws a 3D
   mesh flat, seen from above, and the numbers would be on top of each other. 3D comes with
   vedo in 3.1.

## Examples

| Example | Shows |
| --- | --- |
| `exs_flw_diff2.py` | Node and element numbers of a mesh written by hand |
| `exs_bar2_lb.py` | Node, dof and element numbers of a truss. It had no figure before |
| `exs_flw_ring.py` | Where the named sides are after the nodes have been moved |
| `exm_stress_2d_materials.py` | Materials, support and load in a mesh from Gmsh |
| `exm_stress_2d.py` | Support and load in a structured mesh |

The other examples are unchanged. They would show the same thing again.

## Documentation and tests

The mesh guide has the section "Check the mesh in a figure". The tests in
`tests/test_mesh_plots.py` read the numbers, positions and colours from the figure, and run
the code in the guide. The docstrings of `draw_mesh` and `draw_node_circles` described
arguments that do not exist and the wrong figure, and are corrected.
