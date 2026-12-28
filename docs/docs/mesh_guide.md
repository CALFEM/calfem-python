# Mesh generation with CALFEM

Included in the Python version of CALFEM is a mesh generation library
based on GMSH. The library encapsulates the usage of GMSH transparently
for the user. It will also parse the output from GMSH and create the
necessary data structures required by CALFEM for solving finite element
problems.

For the general finite element workflow and the standard CALFEM
function groups, see the
[CALFEM manual](https://calfem-python-manual.readthedocs.io/en/latest/).
This guide focuses on the Python mesh generation API and should remain
the local reference for geometry and mesh workflows.

Mesh generation in CALFEM is divided in three steps:

> 1.  Defining the geometry of the model.
> 2.  Creating a finite element mesh with the desired elements and
>     properties
> 3.  Extracting data structures that can be used by CALFEM.

The following sections describe these steps.

## What is a mesh?

A mesh in CALFEM is five variables. For a small mesh you can write them by hand. This
is a wall of two materials with one element in each:

```text
4-------5-------6
|       |       |
|   1   |   2   |       The left side has marker 10
|       |       |       The right side has marker 20
1-------2-------3
```

``` Python
import numpy as np

# Coordinates of node 1, 2, ..., 6
coords = np.array([
    [0.0, 0.0], [1.0, 0.0], [2.0, 0.0],
    [0.0, 1.0], [1.0, 1.0], [2.0, 1.0]
])

# Dofs of node 1, 2, ..., 6
dofs = np.array([[1], [2], [3], [4], [5], [6]])

# Dofs of element 1 and 2, counterclockwise
edof = np.array([
    [1, 2, 5, 4],
    [2, 3, 6, 5]
])

# Dofs on the boundaries with marker 10 and 20
bdofs = {10: [1, 4], 20: [3, 6]}

# Element 1 has material 1 and element 2 has material 2
element_markers = np.array([1, 2])
```

| Variable | Content | Shape |
| --- | --- | --- |
| `coords` | One row of coordinates for each node | (nodes, 2), or (nodes, 3) in 3D |
| `dofs` | One row of dof numbers for each node, starting with 1 | (nodes, dofs per node) |
| `edof` | One row of dof numbers for each element | (elements, nodes per element * dofs per node) |
| `bdofs` | Dictionary with the dofs on the boundary for each marker | |
| `element_markers` | The marker of the region that each element belongs to | (elements,) |

With two dofs per node the first rows of `dofs` are `[1, 2]` and `[3, 4]`, and the first
row of `edof` is `[1, 2, 3, 4, 9, 10, 7, 8]`.

These variables are all that the calculation needs. The left side of the wall has the
temperature 100 and the right side 0. The conductivity is 1 in the first material and 3
in the second:

``` Python
import calfem.core as cfc
import calfem.utils as cfu

conductivity = {1: 1.0, 2: 3.0}

K = np.zeros((dofs.size, dofs.size))
f = np.zeros((dofs.size, 1))
ex, ey = cfc.coordxtr(edof, coords, dofs)

for eltopo, elx, ely, marker in zip(edof, ex, ey, element_markers):
    D = conductivity[marker]*np.eye(2)
    Ke = cfc.flw2i4e(elx, ely, [1, 2], D)
    K = cfc.assem(eltopo, K, Ke)

bc = np.array([], int)
bc_val = np.array([])
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, 10, 100.0)
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, 20, 0.0)

a, r = cfc.solveq(K, f, bc, bc_val)
```

The temperature between the materials is 25.

For larger meshes a mesh generator writes the same five variables. Here is the same wall
with small elements. The loop above works without changes, and the temperature between
the materials is still 25:

``` Python
import calfem.geometry as cfg
import calfem.mesh as cfm

g = cfg.Geometry()

for point in [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]]:
    g.point(point)

g.line([0, 1])              # line 0
g.line([1, 2])              # line 1
g.line([2, 5], marker=20)   # line 2
g.line([5, 4])              # line 3
g.line([4, 3])              # line 4
g.line([3, 0], marker=10)   # line 5
g.line([1, 4])              # line 6

g.surface([0, 6, 4, 5], marker=1)
g.surface([1, 2, 3, 6], marker=2)

mesh = cfm.GmshMesh(g, el_type=3, el_size_factor=0.2)
coords, edof, dofs, bdofs, element_markers = mesh.create()
```

A corner belongs to both boundaries that meet there. Lines without a marker are collected
under marker 0 in `bdofs`. To get node numbers instead of dofs, for example along the left
side, use:

``` Python
dofs_per_node = dofs.shape[1]
nodes = np.unique((np.array(bdofs[10]) - 1)//dofs_per_node + 1)
```

The next section shows how to see the variables in a figure. After that come simple meshes
without a mesh generator. The rest of this guide shows how to describe other geometries and
use the mesh generator.

## Check the mesh in a figure

First, `cfu.disp_mesh(coords, edof, dofs, bdofs, element_markers)` in `calfem.utils` writes a table with
the number of nodes and elements, the size of the mesh, and what each marker has.

Draw the numbers and markers on top of the mesh before you solve the problem. Then you can
see that the element topology is right and that the boundary conditions are on the right
side. Here is the wall that was written by hand:

``` Python
import calfem.vis_mpl as cfv

ex, ey = cfc.coordxtr(edof, coords, dofs)

cfv.figure()
cfv.draw_mesh(coords, edof, dofs_per_node=1, el_type=3, color="gray")
cfv.draw_node_numbers(coords)
cfv.draw_dof_numbers(coords, dofs)
cfv.draw_element_numbers(ex, ey)
cfv.draw_element_markers(ex, ey, element_markers)
cfv.draw_boundary_markers(bdofs, coords, dofs)
cfv.show_and_wait()
```

![The wall with node, dof and element numbers and markers](images/mesh_numbers.png)

| Function | Draws |
| --- | --- |
| `draw_node_numbers` | The node numbers, in black above the nodes |
| `draw_dof_numbers` | The dof numbers, in blue below the nodes |
| `draw_element_numbers` | The element numbers, in circles |
| `draw_element_markers` | The regions in different colors, with the marker in a box |
| `draw_boundary_markers` | The boundary nodes in different colors, with the marker in a box |

Use only the functions you need. For a truss or a frame, draw the elements with `eldraw2`
instead of `draw_mesh`.

In a mesh with more than about 100 elements the numbers cover each other. Zoom in, or choose
what to draw. This draws only the nodes on the left side:

``` Python
dofs_per_node = dofs.shape[1]
left = np.unique((np.array(bdofs[10]) - 1)//dofs_per_node + 1)
cfv.draw_node_numbers(coords, nodes=left)
```

`draw_element_numbers` has the argument `elements`, and `draw_boundary_markers` has
`markers`. The functions do not draw meshes in 3D.

## Rectangles and boxes

`calfem.structured` makes simple meshes without a geometry and without Gmsh. You give the
grid lines, and there is one element between two lines:

``` Python
import calfem.structured as cfst

x = np.linspace(0, 2, 11)
y = np.linspace(0, 1, 6)
coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(x, y)
```

The lines do not need to have the same distance. Use for example `x = [0, 0.1, 0.3, 1, 2]`
for smaller elements to the left. `rect_mesh` makes quads with 4 nodes. Use `el_type=2` for
triangles and `el_type=16` for quads with 8 nodes. `box_mesh(x, y, z)` makes solid elements
with 8 nodes.

The sides have the names `left`, `right`, `bottom` and `top`. In 3D there are also `front`
and `back`, and `bottom` and `top` are in the z-direction:

``` Python
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "left", 100.0)
```

All elements have marker 0. Change the markers to use different materials, here for the
right half:

``` Python
ex, ey = cfc.coordxtr(edof, coords, dofs)
element_markers[ex.mean(axis=1) > 1] = 1
```

You can move the nodes afterwards to get other shapes. This is a quarter of a pipe, where
the rectangle has the radius along x and the angle along y:

``` Python
coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
    np.linspace(1, 2, 11), np.linspace(0, np.pi/2, 21))

r = coords[:, 0]
angle = coords[:, 1]
coords = np.column_stack((r*np.cos(angle), r*np.sin(angle)))
```

The elements must still have their nodes counterclockwise after the move. The complete
calculation is in `examples/exs_flw_ring.py`.

## Loads along an edge

A load that is evenly distributed along a boundary is added to `f` with one call. Here is a
plate with the size 4 x 1 and the thickness 0.1, with a pressure on the top side:

``` Python
t = 0.1
p = 5000.0

coords, edof, dofs, bdofs, element_markers = cfst.rect_mesh(
    np.linspace(0, 4, 9), np.linspace(0, 1, 3), dofs_per_node=2)

f = np.zeros((dofs.size, 1))
q = [0.0, -p*t]
cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "top", q)
```

`q` is the load per unit length, with one value for each dof in a node. For plane stress it
is `[qx, qy]`, and a load per unit area is multiplied by the thickness. If you know the total
force, divide it by the length of the boundary. For heat flow `q` is a number, for example
`5.0`.

The function works for all meshes in this guide, with the name or the number of the boundary.
The nodes at the ends get half as much as the nodes between them.

`apply_edge_load` does the same as this loop over the element sides on the boundary, where
`edge2f` calculates the integral of N^T q along one side:

``` Python
f = np.zeros((dofs.size, 1))

edges = cfu.boundary_edof(edof, coords, dofs, bdofs, "top")
ex_edge, ey_edge = cfc.coordxtr(edges, coords, dofs)

for eltopo, elx, ely in zip(edges, ex_edge, ey_edge):
    fe = cfc.edge2f(elx, ely, q)
    f[eltopo - 1] += fe
```

`edges` has one row of dofs for each side, like `edof` has for each element. Write the loop
yourself when the load is not the same along the boundary. In this example the load
increases from the left to the right:

``` Python
f = np.zeros((dofs.size, 1))

for eltopo, elx, ely in zip(edges, ex_edge, ey_edge):
    x_middle = (elx[0] + elx[1])/2
    fe = cfc.edge2f(elx, ely, [0.0, -p*t*x_middle/4])
    f[eltopo - 1] += fe
```

`examples/exs_pipe_pressure.py` has a pressure on a curved boundary, where the direction is
different for each side.

| Function | Use it for |
| --- | --- |
| `apply_edge_load` | An evenly distributed load on the outside of the model |
| `boundary_edof` and `edge2f` | Loads that change along the boundary |
| `apply_traction_linear_element` | A line inside the model, for example between two materials. The mesh needs `return_boundary_elements=True` |
| `apply_force` | The same force in every node |

`apply_force_total` divides a force equally between the nodes. The total is right, but the
nodes at the ends get too much, which gives an error close to the load. The error is larger
if the sides have different length.

## Required modules for geometry and mesh generation

To use the CALFEM geometry and mesh generation routines, we use the
following import directives:

``` Python
import calfem.geometry as cfg
import calfem.mesh as cfm
import calfem.vis_mpl as cfv
```

## Defining geometry

Geometry in CALFEM is described using the **Geometry** class. A
**Geometry**-object will hold all points, lines and surfaces describing
the geometry. This object is also what is passed to the mesh generation
routines in the following sections.

A **Geometry**-object, *g*, is created with the following code:

``` Python
g = cfg.Geometry()
```

This creates a **Geometry** object which will be used to described our
geometry. Next we define the points that will be used to define lines,
splines or ellipses. In this example we define a simple triangle:

``` Python
g.point([0.0, 0.0]) # point 0
g.point([5.0, 0.0]) # point 1
g.point([2.5, 4.0]) # point 2
```

The points are connected together with spline-elements. These can have 2
or three nodes. In this case we only use 2 node splines (lines):

``` Python
g.spline([0, 1]) # line 0
g.spline([1, 2]) # line 1
g.spline([2, 0]) # line 2
```

Finally we create the surface by defining what lines make up the
surface:

``` Python
g.surface([0, 1, 2])
```

To display our geometry, we use the calfem.vis module:

``` Python
cfv.drawGeometry(g)
cfv.showAndWait()
```

Running this example will show the following window with a simple
rectangle:

![image](images/mesh1.png)

## Creating a mesh

To create a mesh we need to create a GmshMesh object and initialize this
with our geometry:

``` Python
mesh = cfm.GmshMesh(g)
```

Next, we need to set some desired properties on our mesh:

``` Python
mesh.el_type = 3          # Element type is quadrangle
mesh.dofs_per_node = 1     # Degrees of freedom per node
mesh.el_size_factor = 0.15 # Element size Factor
```

The *el_type* property determines the element used for mesh generation.
Elements that can be generated are:

> - 2 - 3 node triangle element
> - 3 - 4 node quadrangle element
> - 5 - 8 node hexahedron
> - 16 - 8 node second order quadrangle

The *dofs_per_node* defines the number of degrees of freedom for each
node. *el_size_factor* determines the coarseness of the mesh.

To generate the mesh and at the same time get the needed data structures
for use with CALFEM we call the **.create()** method of the mesh object:

``` Python
coords, edof, dofs, bdofs, elementmarkers = mesh.create()
```

The returned data structures are:

> - coords - Node coordinates
> - edof - Element topology
> - dofs - Degrees of freedom per node
> - bdofs - Boundary degrees of freedom. Dictionary containing the dofs
>   for each boundary marker. More on markers in the next section.
> - elementmarkers - Array of integer markers. Row i contains the marker
>   of element i. Can be used to determine what region an element is in.

To display the generated mesh we can use the **drawMesh()** function of
the calfem.vis module:

``` Python
cfv.figure() 

# Draw the mesh.

cfv.drawMesh(
    coords=coords, 
    edof=edof, 
    dofs_per_node=mesh.dofsPerNode, 
    el_type=mesh.elType, 
    filled=True, 
    title="Example 01"
        ) 
```

Running the example will produce the following mesh with quad elements:

![image](images/mesh2.png)

Changing the *elType* property to 2 (`mesh.elType = 2`) will produce a
mesh with triangle elements instead:

![image](images/mesh3.png)

## Specifying boundary markers

To assist in assigning boundary conditions, markers can be defined on
the geometry, which can be used to identify which dofs are assigned to
nodes, lines and surfaces.

In this example we add a marker, 10, to line number 2. Markers are added
as a parameter to the .spline() method of the **Geometry** object as
shown in the following code:

``` Python
g.spline([0, 1]) # line 0
g.spline([1, 2]) # line 1
g.spline([2, 0], marker=10) # line 2 with marker 10
```

It is also possible to assign markers to points. The marker parameter is
added to the *.point()* method of the **Geometry** object.

``` Python
g.point([0.0, 0.0])             # point 0
g.point([5.0, 0.0], marker=20)  # point 1
g.point([2.5, 4.0])             # point 2
```

In the same way markers can be added to surfaces as well.

## Extracting dofs defined by markers

To extract the dofs defined by the marker we use the *bdofs* dictionary
returned when the mesh was created by the *.create()* method. If we
print the bdofs dictionary we get the following output:

```text
{20: [2], 0: [1, 2, ... , 67], 10: [1, 3, 68, ... , 98]}
```

If we examine the output we see that there is a key, 10, containing the
dofs of the number 2 line. We also have the key 20 with a single dof 2
in this case. If the *dofsPerNode* property in the mesh generator was
set to 2 the marker 20 would have contained 2 integers.

## Import a mesh from Gmsh

A geometry that is difficult to describe in Python can be drawn and meshed in the Gmsh
program. Put the boundaries and the materials in physical groups before you save the mesh. In
the .geo file they look like this:

```text
Physical Surface("steel", 7) = {1};
Physical Curve("fixed", 10) = {4};
Physical Curve("loaded", 20) = {2};
```

`import_mesh` reads the saved mesh and returns the same five variables as the mesh generator:

``` Python
import calfem.io as cfio

coords, edof, dofs, bdofs, element_markers = cfio.import_mesh("part.msh", dofs_per_node=2)

bc = np.array([], int)
bc_val = np.array([])
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "fixed", 0.0)

f = np.zeros((dofs.size, 1))
cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "loaded", [1000.0, 0.0])
```

The keys in `bdofs` are the names of the groups. A group without a name gets its number.
`element_markers` always has the number of the group, here 7 for steel, and 0 for elements
without a group.

All elements must be of the same type: triangles with 3 or 6 nodes, quads with 4 or 8 nodes,
tetrahedra with 4 nodes or hexahedra with 8 nodes. If Gmsh leaves some triangles in a mesh
with quads, choose another recombination algorithm, for example "simple full-quad". For quads
with 8 nodes, choose incomplete elements.

## Complete example with a solver

To illustrate the workflow of the mesh generation modules we implement a
complete 2D plane stress solver.

### Updated module imports

We need to add some additional import directives, such as the core
calfem module as well as the *calfem.utils* module. We will also need
NumPy as well as the standard math routines:

``` Python
import calfem.core as cfc
import calfem.geometry as cfg
import calfem.mesh as cfm
import calfem.vis_mpl as cfv
import calfem.utils as cfu

import numpy as np
```

### Problem variables and constants

To make it easier to update our example we define a number of variables
describing our problem. First some geometric parameters describing our
module, in this case a simple rectangular beam:

``` Python
l = 5.0 # length
h = 1.0 # height
t = 0.2 # thickness
```

Next, we define our material properties we will need later in the code:

``` Python
v = 0.35        # Poisson
E = 2.1e9       # Young modulus
ptype = 1       # plane stress
ep = [ptype,t]
D = cfc.hooke(ptype, E, v)
```

To make it easier to read our code we define 3 constants, which we will
use instead of numerical markers.

``` Python
left_support = 10
right_support = 20
top_line = 30
```

### Creating a Geometry object

We are now ready to create a **Geometry** object describing our
geometry:

``` Python
g = cfg.Geometry()

g.point([0.0, 0.0], marker = left_support)  # point 0
g.point([l, 0.0], marker = right_support)   # point 1
g.point([l, h])                     # point 2
g.point([0.0, h])                   # point 3

g.spline([0, 1])                    # line 0
g.spline([1, 2])                    # line 1
g.spline([2, 3], marker = top_line)         # line 3
g.spline([3, 0])                    # line 3

g.surface([0, 1, 2, 3])
```

To show the geometry you can use:

``` Python
cfv.draw_geometry(g)
cfv.showAndWait()
```

The finished geometry is shown in below:

![image](images/tut2-1.png)

### Creating a quad mesh

A quadrilateral mesh is now created with the following code. Please not
that we use the *dofsPerNode* property to specify 2 dofs per node as
this is a mechanical example.

``` Python
mesh = cfm.GmshMesh(g)

mesh.elType = 3             # Type of mesh 
mesh.dofsPerNode = 2        # Factor that changes element sizes
mesh.elSizeFactor = 0.10    # Factor that changes element sizes

coords, edof, dofs, bdofs, elementmarkers = mesh.create()
```

As previous, to show the finished mesh you can use:

``` Python
cfv.figure()
cfv.draw_mesh(
    coords=coords,
    edof=edof,
    dofs_per_node=mesh.dofsPerNode,
    el_type=mesh.elType,
    filled=True)
cfv.showAndWait()
```

The finished mesh is shown belo:

![image](images/exm0_2.png)

### Implementing a CALFEM solver

We now have the necessary input to implement a simple CALFEM solver.
First, we create some convenience variables, nDofs (total number of
dofs), ex and ey (element x and y coordinates).

``` Python
nDofs = np.size(dofs)
ex, ey = cfc.coordxtr(edof, coords, dofs)
```

The global stiffness matrix can now be allocated:

``` Python
K = np.zeros([nDofs,nDofs])
```

For larger problems please consider using sparse matrices instead.

To make the assembly loop less cluttered we use the *zip()* method to
extract rows from *edof*, *ex* and *ey* to *eltopo*, *elx* and *ely*.
The loop then becomes:

``` Python
for eltopo, elx, ely in zip(edof, ex, ey):
    Ke = cfc.planqe(elx, ely, ep, D)
    cfc.assem(eltopo, K, Ke)
```

Please not the difference from standard MATLAB CALFEM that the `assem`
routine does not require returning the K matrix on the left side as the
assembly is done in place. The exceptions are lists and the sparse types
`csr_matrix` and `csc_matrix`. `K = cfc.assem(eltopo, K, Ke)` works for all types.

Next, we need to setup our boundary conditions. Two empty arrays are
created, *bc* for storing the dof to prescribe and and a second *bcVal*
for storing the prescribed values.

``` Python
bc = np.array([],'i')
bcVal = np.array([],'f')
```

To prescribe a boundary condition the utility function *applybc()* is
used. This function takes the boundary dictionary as input and applies
the boundary condition to the correct dofs. Here we prescribe the left
support as fixed and the right support fixed in y-direction.

``` Python
bc, bcVal = cfu.applybc(bdofs, bc, bcVal, left_support, 0.0, 0)
bc, bcVal = cfu.applybc(bdofs, bc, bcVal, right_support, 0.0, 2)
```

Now, we have some data structures that can be used by CALFEM. If there
is no force and displacement, nothing happens. If we applied force `f`
and calculate the displacement, then we can solve the equation to obtain
more data to plot. These next steps are left in the next examples.
