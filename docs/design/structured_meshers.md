# Structured meshers in pure Python (track 2.2)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A mesh of a rectangle should not need a geometry, a mesh generator and Gmsh. With a small
mesher in Python:

- a student can read how a mesh is made
- a script gives the same node numbers on all computers, which suits hand-ins and tests
- a convergence study only changes the number of elements
- notebooks in the browser (3.5) can make meshes, where Gmsh is not available

Gmsh remains the tool for all other geometries.

## Functions

Two functions in a new module, `calfem.structured`, which does not import Gmsh:

| Function | Elements |
| --- | --- |
| `rect_mesh(x, y, el_type=3, dofs_per_node=1)` | 3 node triangles (2), 4 node quads (3), 8 node quads (16) |
| `box_mesh(x, y, z, dofs_per_node=1)` | 8 node hexahedra |

They return the five [mesh arrays](mesh_arrays.md):

```python
import calfem.structured as cfst

x = np.linspace(0, 2, 11)
y = np.linspace(0, 1, 6)
coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(x, y)
```

`x` and `y` are the grid lines, not a length and a number of elements. The student sees
where the nodes are, and can make the elements smaller where it is needed:
`x = [0, 0.1, 0.3, 1]`.

The nodes are numbered along x first, then y, as when one reads a table from below. The
code is written as loops over the elements, not as compact NumPy, since it is meant to be
read. A mesh with 100 x 100 elements takes 0.05 s.

### Boundaries

`bdofs` has one entry for each side, with a name:

```python
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "left", 100.0)
```

The names are `left`, `right`, `bottom` and `top`, and in 3D also `front` and `back`.
`apply_bc` and `apply_force_total` work with names without changes.

### Different materials

All elements get marker 0. The student changes the markers with the element coordinates:

```python
ex, ey = cfc.coordxtr(edof, coords, dofs)
element_markers[ex.mean(axis=1) > 1] = 1
```

The wall with two materials in the mesh guide gives 25 degrees in the middle also with
this mesh.

### Other shapes

The nodes can be moved after the mesh has been made. This gives a quarter of a ring, where
`x` is the radius and `y` the angle:

```python
coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
    np.linspace(1, 2, 11), np.linspace(0, np.pi/2, 21))

r, angle = coords.T
coords = np.column_stack((r*np.cos(angle), r*np.sin(angle)))
```

With the temperature 100 on the inside and 0 on the outside, compared with the exact
solution:

| Elements along r | Largest error in temperature | Heat flow (exact 226.618) |
| --- | --- | --- |
| 5 | 0.0298 | 227.492 |
| 10 | 0.0075 | 226.837 |
| 20 | 0.0019 | 226.673 |
| 40 | 0.0005 | 226.632 |

The error is divided by four when the elements are halved, as the theory says. The
example `exs_flw_ring.py` shows this.

## Found on the way: loads along an edge

`apply_force_total` gives every node on an edge the same force. For an evenly distributed
load the corner nodes should have half as much as the others. In a bar in tension with 4
elements over the height, the displacement at the loaded end varies between 15.5 and
17.0 instead of being 16.0 everywhere. With half the force in the corners it is 16.0.

The total force is right, and the error is local. The function has always worked like
this, also with Gmsh and in 3.6, so it is not a part of 2.2. It is
now described in the docstring. A function for distributed loads is decided in 2.4.

## Decisions

1. **Grid lines or length and number of elements?** Grid lines, `x` and `y`.
   One `linspace` more to write, but nothing is hidden and uneven elements are possible.
2. **Names or numbers for the boundaries?** Names. The mesh arrays then allow
   both, since Gmsh only has numbers. The alternative is fixed numbers, for example 1 to 4,
   which one has to look up.
3. **A new module or `calfem.mesh`?** A new module, since `calfem.mesh` can not
   be imported without Gmsh.
4. **Beams, frames and shapes with holes?** No. Frames are written by hand,
   which is a part of the exercise, and holes are made with Gmsh.
