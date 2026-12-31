# The mesh arrays (track 2.1)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A mesh in CALFEM is five plain arrays and lists. A student should be able to write them
by hand for two elements, print them for a large mesh, and see that they are the same
thing. If every mesher returns exactly these, the rest of the script does not depend on
which mesher was used. The simple meshers in 2.2 need this to be decided first.

```python
coords, edof, dofs, bdofs, element_markers = mesh.create()
```

## The arrays

Measured for triangles and quads with 3, 4, 6, 8 and 9 nodes and for hexahedra, with one
to three dofs per node:

| Name | Content | Shape |
| --- | --- | --- |
| `coords` | Row i has the coordinates of node i+1 | (nodes, 2) or (nodes, 3) |
| `dofs` | Row i has the dof numbers of node i+1, from 1 without gaps | (nodes, dofs per node) |
| `edof` | Row i has the dof numbers of element i+1 | (elements, nodes per element * dofs per node) |
| `bdofs` | Dictionary: marker -> sorted list of the dofs on that boundary, each once | |
| `element_markers` | The marker of the region that element i+1 belongs to | (elements,) |

- The nodes in an element are counterclockwise, also when the geometry is drawn
  clockwise. In a hexahedron the bottom face comes first, as in `soli8e`.
- The nodes of `flw2i8e` come in the order of the element: corners first, then the
  middle of the sides 1-2, 2-3, 3-4 and 4-1.
- A corner belongs to both boundaries that meet there.
- Marker 0 in `bdofs` collects the lines without a marker.
- The markers in `bdofs` are numbers from Gmsh and names from `calfem.structured`.

## What was changed

### 1. Quad meshes could have holes

When quads are asked for, Gmsh makes triangles and joins them in pairs. Sometimes
triangles are left over. CALFEM dropped them without a message, and the model had
holes. It affected `el_type` 3 and 16, also in 3.6 up to 3.6.16.

| 4 simple shapes, 6 sizes, 3 algorithms | Meshes | With holes |
| --- | --- | --- |
| Triangles | 72 | 0 |
| Quads with 4 or 8 nodes | 144 | 48 |

In the worst case 28 % of the area was missing: the triangle in the mesh guide, with
`el_size_factor = 2`. Small elements give small holes that are hard to see in a figure.
If a node loses all its elements, `K` is singular and the solver complains. Otherwise the
result is simply wrong.
None of the 14 mesh examples that were checked has holes. Six examples for VTK, ParaView
and Qt were not checked.

If triangles are left, the geometry is now meshed again with the Gmsh setting that only
gives quads (`Mesh.RecombinationAlgorithm = 3`). With that setting none of the 144
meshes has holes. If elements are still missing, a `ValueError` is raised. The meshes
that had no holes are exactly the same as before, so old results do not change. The fix
is also on `maint/3.6`.

### 2. The wrong element type gave an empty mesh

Asking for hexahedra or tetrahedra in a 2D geometry gave an empty `edof` and no message.
It now raises a `ValueError` that names `el_type`.

### 3. Small differences

| Before | Now |
| --- | --- |
| `element_markers` was a list | An array, so that `edof[element_markers == 7]` works |
| `edof` was `int32` or `int64`, depending on the dofs per node | Always `int64` |
| The dofs in `bdofs` had no defined order | Sorted |
| The documentation of `create_mesh` said that it returns an object | It says the five arrays |

A script that compares or loops over `element_markers` works as before. One that uses
list methods, such as `element_markers.index(7)`, must change.

### 4. Results outside the five arrays

The mesh generator also has `nodesOnCurve`, `nodesOnSurface`, `nodesOnVolume` and
`topo`. The first three count nodes from 0, unlike everything else, and `topo` only
exists with more than one dof per node.

They are left for old scripts, but other meshers do not need them. The guide shows how
to get node numbers from the five arrays. `return_boundary_elements`,
which is needed for loads along curved lines, is reviewed in 2.4.

## Documentation

The mesh guide starts with the section "What is a mesh?": two elements by hand, the table
above, and the same element loop with the arrays from Gmsh. The tests run its code.

## Tests

`check_mesh_arrays` in `tests/test_mesh.py` checks everything in the list above for a
mesh, and that the total area is right. It is used for Gmsh now and for the meshers in
2.2. `tests/test_quad_mesh.py` tests the holes, and is also on `maint/3.6`.
