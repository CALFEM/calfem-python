# Loads along edges, Gmsh and mesh import (track 2.4)

Proposal, not decided. Based on a prototype outside the repository.

This is a working document for developers and is not part of the published
documentation.

The three parts do not depend on each other. Part 1 matters most, since it affects results
in the courses.

# Part 1: Loads along edges

## What exists today

| Function | Load | Result |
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

### apply_traction_linear_element

The integration is right. The limits are around it:

| Case | What happens |
| --- | --- |
| 3 and 4 node elements, two dofs per node | Right |
| 8 node elements | Prints "Wrong element type". **The load is zero** and the script goes on |
| A marked point on the same line | The same: a message and no load |
| A marker that does not exist | The same: a message and no load |
| Heat flow, one dof per node | An error about shapes from NumPy |
| `f` with shape (n,) | An error about shapes from NumPy |
| Meshes from `calfem.structured` or written by hand | Can not be used |

It needs `boundaryElements`, a sixth variable from the mesher that is only returned with
`return_boundary_elements=True`. It has dictionaries with the names from the file format of
Gmsh. It is not one of the five [mesh arrays](mesh_arrays.md). The docstring does not say that
`q` is force per length, so that the thickness must be included.

**Conclusion:** the function should be improved, so that it never leaves out a load. But a new
function is also needed, one that works with the five mesh arrays from any mesher.

## Suggestion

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

For scripts where the load is not the subject, there is one call that does the loop above. It
replaces `apply_force_total`:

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

It keeps its name and arguments, and uses `edge2f` inside. It then also works for 8 node
elements and one dof per node, and skips marked points. A wrong marker raises a `ValueError`
instead of a message.

# Part 2: A stable Gmsh layer

Tested:

| Problem | What happens |
| --- | --- |
| An error while meshing, for example a misspelled algorithm | Gmsh stays open and a temporary directory is left on the disk |
| The script has its own Gmsh session | `create()` closes it |
| `initialize_gmsh = False`, first 8 node and then 4 node quads | The setting for 8 nodes remains, and the second mesh gives an error |
| `gmsh_exec_path` | Is ignored without a message, since the Python module for Gmsh is always used |

Suggestion: always clean up, also after an error. Only close Gmsh if CALFEM opened it. Set all
options for each mesh. Remove the code that starts the Gmsh program, and give a warning if
`gmsh_exec_path` is used. The meshes must be the same as before, which is tested by comparing
meshes before and after the change.

# Part 3: Mesh import and export

Most of this exists: `calfem.io` has `write_mesh` and `read_mesh` with meshio, with tests and an
example. What is missing is the markers. A mesh file from Gmsh with the line "loaded" and the
surface "steel" gives `coords`, `edof` and `dofs`, but no `bdofs` or `element_markers`, so no
boundary conditions can be applied. The information is in the file.

Suggestion: a new function that returns the five mesh arrays, like all meshers:

```python
coords, edof, dofs, bdofs, element_markers = cfio.import_mesh("part.msh", dofs_per_node=2)
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "loaded", 0.0)
```

`bdofs` has the names of the groups, or the numbers if they have no names. `element_markers`
always has numbers. `read_mesh` is unchanged. Tested first with files from Gmsh. Other formats
store groups in different ways and are added when someone needs them.

**A bug found on the way:** `export_vtk_stress` ignores `filename` and always writes to
`exm6.vtk`. This is also in 3.6.17.

# Decisions

1. **Both the loop and `apply_edge_load`?** Suggestion: yes. The loop shows the integral. But
   without a function that is as short as `apply_force_total`, scripts will keep using that.
2. **What happens with `apply_force_total`?** Suggestion: it stays unchanged for old scripts, and
   its docstring refers to `apply_edge_load`. A warning would come in all old course scripts.
3. **Improve `apply_traction_linear_element` or remove it?** Suggestion: improve it as above. It
   is needed for lines inside the model, and old scripts use it.
4. **Force per length, or traction and thickness?** Suggestion: per length. It works the same
   way for heat flow and does not need another argument.
5. **Surface loads in 3D?** `apply_force_total_3d` has the same error. Suggestion: not now, but
   `boundary_edof` also finds the sides of solid elements, so only the function for one side is
   missing.
6. **Remove the code that starts the Gmsh program?** Suggestion: yes. It has not been used by
   default since the Python module came, and is not tested.
7. **Where is `export_vtk_stress` fixed?** Suggestion: on `maint/3.6` first, carried forward to
   `develop`.

# Work

One commit for each part.

1. Part 1: the three functions and the changes in `apply_traction_linear_element`, with
   docstrings. Tests: the bar, the pipe, heat flow, all element types, comparison with Gmsh, and
   the errors. A section in the mesh guide. The tutorial `exm_tutorial_2.py` and
   `exm_stress_2d_materials.py` use `apply_edge_load`, which changes their stored output a little.
   A new example shows the pipe with the loop.
2. Part 2: clean up, sessions and options, with a test for each row in the table.
3. Part 3: `import_mesh` with tests, and the fix of `export_vtk_stress`.
4. `migration_4.md`, ROADMAP, and this document as a record.
