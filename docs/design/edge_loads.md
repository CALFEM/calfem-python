# Loads along edges, Gmsh and mesh import (track 2.4)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

The three parts do not depend on each other.

# Part 1: Loads along edges

## What existed before

| Function | Load | Result in 3.6 |
| --- | --- | --- |
| `apply_force` | The same force in every node | The total depends on the number of nodes |
| `apply_force_total` | A total force, divided equally between the nodes | Right total, wrong distribution |
| `apply_traction_linear_element` | A load per length, integrated along the edge | Right, but only in one case |

### apply_force_total

For an evenly distributed load, a node should have a force in proportion to the length of the
element sides beside it. A corner gets half as much as the other nodes. With uneven elements
or 8 node elements the difference is larger.

A bar in tension, 8 x 4 with 8 elements along the bar and 4 over the height. The exact
displacement at the loaded end is 16.0 in all nodes:

| Element | Height of the elements | `apply_force_total` | Integrated load |
| --- | --- | --- | --- |
| 3 node triangle | equal | 15.3 to 17.4 | 16.0 |
| 4 node quad | equal | 15.1 to 18.1 | 16.0 |
| 8 node quad | equal | 15.4 to 18.6 | 16.0 |
| 3 node triangle | 0.5, 0.5, 1.5, 1.5 | 10.1 to 25.9 | 16.0 |
| 4 node quad | 0.5, 0.5, 1.5, 1.5 | 9.2 to 28.6 | 16.0 |
| 8 node quad | 0.5, 0.5, 1.5, 1.5 | 9.0 to 30.5 | 16.0 |

The error is largest close to the load. For a cantilever 5 x 1 with a load on top, the largest
displacement is 2.9 % too large with 23 elements and 0.9 % with 284.

The function can not be corrected, since `bdofs` does not say how long the sides are.

### apply_traction_linear_element in 3.6

The integration was right. The limits were around it:

| Case | What happened |
| --- | --- |
| 3 and 4 node elements, two dofs per node | Right |
| 8 node elements | Prints "Wrong element type". **The load is zero** and the script goes on |
| A marked point on the same line | The same: a message and no load |
| A marker that does not exist | The same: a message and no load |
| Heat flow, one dof per node | An error about shapes from NumPy |
| `f` with shape (n,) | An error about shapes from NumPy |
| Meshes from `calfem.structured` or written by hand | Can not be used |

The function needs `boundaryElements`, a sixth variable from the mesher that is only returned with
`return_boundary_elements=True`. It has dictionaries with the names from the file format of
Gmsh. It is not one of the five [mesh arrays](mesh_arrays.md). The docstring did not say that
`q` is force per length, so that the thickness must be included.

**Conclusion:** the function was improved, so that it never leaves out a load. But a new
function was also needed, one that works with the five mesh arrays from any mesher.

## The new functions

The load is integrated in the same way as the elements: a small function for one side, and a
loop over the sides. Two new functions:

| Function | Returns |
| --- | --- |
| `cfu.boundary_edof(edof, coords, dofs, bdofs, marker)` | The dofs of the element sides on a boundary, one row for each side, like `edof` |
| `cfc.edge2f(ex, ey, q)` | `fe` for a side with 2 or 3 nodes and the load `q` per length |

```python
q = [2.0, 0.0]        # force per length: traction times thickness

edges = cfu.boundary_edof(edof, coords, dofs, bdofs, "right")
ex_edge, ey_edge = cfc.coordxtr(edges, coords, dofs)

for eltopo, elx, ely in zip(edges, ex_edge, ey_edge):
    fe = cfc.edge2f(elx, ely, q)
    f[eltopo - 1] += fe
```

This is the integral of N^T q from the lecture notes. `q` has one value for each dof in a
node: two for plane stress, and one for heat flow, `q=5.0`. Inside, `edge2f` is written like
the other elements, with `gauss_points`, N and the length of the side.

The student can change the loop. Pressure in a pipe, where the direction is different for
each side:

```python
for eltopo, elx, ely in zip(edges, ex_edge, ey_edge):
    dx = elx[1] - elx[0]
    dy = ely[1] - ely[0]
    normal = np.array([dy, -dx])/np.sqrt(dx**2 + dy**2)     # out of the element
    f[eltopo - 1] += cfc.edge2f(elx, ely, -p*normal)
```

The sides are counterclockwise like the elements, so the normal always points outwards. The
displacement at the inside of a pipe, exact value 1.96667:

| Elements along the radius | 4 node quads | 8 node quads |
| --- | --- | --- |
| 3 | 1.93008 | 1.96024 to 1.96103 |
| 6 | 1.95716 | 1.96517 to 1.96528 |
| 12 | 1.96427 | 1.96631 to 1.96632 |

Loads that vary along the edge, such as water pressure, and convection, which also adds to
`K`, can use the same loop.

The loop for the pipe is in `examples/exs_pipe_pressure.py`.

For scripts where the load is not the subject, there is one call that does the loop above:

```python
cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "right", q)
```

### How the sides are found

`boundary_edof` returns the sides that belong to only one element and have all their nodes on
the boundary. For triangles and quads with 3, 4, 6 and 8 nodes the outer sides were the same as
the lines from Gmsh. A mesh with 40 000 elements takes 0.5 s.

There are two limits:

- **A line inside the model**, for example between two materials, has no such sides. The
  function raises a `ValueError`. `apply_traction_linear_element` works there.
- **The same marker on two opposite sides, one element apart.** The short side between them
  also has all its nodes on the boundary, and is wrongly included. This gives no message. It is
  described in the docstring, and different markers for the two sides solve it.

### Changes in apply_traction_linear_element

It has the same name and arguments, and uses `edge2f` inside. It now also works for 8 node
elements and one dof per node, and skips marked points. A wrong marker or element type raises
a `ValueError` instead of a message.

# Part 2: A stable Gmsh layer

Problems in 3.6:

| Problem | What happened |
| --- | --- |
| An error while meshing, for example a misspelled algorithm | Gmsh stayed open and a temporary directory was left on the disk |
| The script has its own Gmsh session | `create()` closed it |
| Several meshes with `initialize_gmsh = False` | The settings for 8 nodes and for quads remained for the next mesh |
| `gmsh_exec_path` and `additional_options` | Were ignored without a message, since the Python module for Gmsh is always used |

Gmsh is now closed and the directory removed also after an error. If a session was open from
the start, `create()` sets all options that a mesh can change to the default values of Gmsh
first. Afterwards the session gets its own options and current model back. With
`initialize_gmsh = False` the mesh stays as the current model, so that a script can look at it
in Gmsh.

The code that started the Gmsh program is removed. The two arguments without effect give a
warning.

55 meshes, with all output from `create()`, were the same before and after the change. They
were also the same when all were made in one open session, in another order. Each row in the
table has a test in `tests/test_gmsh_session.py`.

**A problem in Gmsh:** version 4.15.2 does not finish for a circle from the built-in geometry
with `Mesh.MeshSizeFromCurvature` 12 or 20. This also happens without CALFEM. `clcurv=True`,
which gives the value 1, works.

# Part 3: Mesh import and export

`calfem.io` already had `write_mesh` and `read_mesh` with meshio. What was missing was the
markers. A mesh file from Gmsh with the line "loaded" and the surface "steel" gave `coords`,
`edof` and `dofs`, but no `bdofs` or `element_markers`, so no boundary conditions could be
applied.

The new function returns the five mesh arrays, like all meshers:

```python
coords, edof, dofs, bdofs, element_markers = cfio.import_mesh("part.msh", dofs_per_node=2)
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "loaded", 0.0)
```

`bdofs` has the names of the groups, or the numbers if they have no names. `element_markers`
always has numbers. `read_mesh` is unchanged. Other formats store groups in different ways and
are added when someone needs them.

Three choices that were made during the work:

- **The file is read with the Python module for Gmsh and not with meshio.** meshio gives only
  one group for a line that belongs to two groups without names, so a boundary condition could
  be lost. The module for Gmsh gives all groups, and is always installed with CALFEM.
- **An element in two groups gives a `ValueError`**, since `element_markers` has one number for
  each element. The older file format, 2.2, also stores such elements twice.
- **Clockwise elements are reversed, and nodes without elements are left out.** Both are common
  in files from Gmsh. The first gives an error in the element functions and the second a
  singular matrix.

**A bug found on the way:** `export_vtk_stress` ignored `filename` and always wrote to
`exm6.vtk`. Without displacements most combinations of results gave an error, and principal
stresses without scalar values were left out. The example also had all elements moved by one
node. This is fixed on `maint/3.6` and `develop`.

# Decisions

1. **Both the loop and `apply_edge_load`.** The loop shows the integral. But without a function
   that is as short as `apply_force_total`, scripts would keep using that.
2. **`apply_force_total` is unchanged** for old scripts, and its docstring refers to
   `apply_edge_load`. A warning would come in all old course scripts.
3. **`apply_traction_linear_element` is improved and not removed.** It is needed for lines
   inside the model, and old scripts use it.
4. **The load is force per length**, and not traction and thickness. It works the same way for
   heat flow and does not need another argument.
5. **No surface loads in 3D now.** `apply_force_total_3d` has the same error as in 2D.
   `boundary_edof` also finds the sides of solid elements, so only the function for one side is
   missing.
6. **The code that started the Gmsh program is removed.** It had not been used by default since
   the Python module came, and was not tested.
7. **`export_vtk_stress` was fixed on `maint/3.6` first** and carried forward to `develop`.

Tests: `tests/test_edge_loads.py`, `tests/test_gmsh_session.py`, `tests/test_import_mesh.py` and
`tests/test_export_vtk.py`.
