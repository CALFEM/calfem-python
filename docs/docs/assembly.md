# Assembly Step by Step

Assembly means that the stiffness of each element is added to the global stiffness matrix `K`. This page
shows where the numbers go, for a plane truss with three bars. It is the truss in `examples/exs_bar2.py`.

## The truss

Each row in `edof` has the dof numbers of one bar: two dofs at its first node and two at its second node.

``` Python
import numpy as np
import calfem.core as cfc
import calfem.utils as cfu

edof = np.array([[1, 2, 5, 6], [5, 6, 7, 8], [3, 4, 5, 6]])
ex = np.array([[0, 1.6], [1.6, 1.6], [0, 1.6]])
ey = np.array([[0, 0], [0, 1.2], [1.2, 0]])
ep = np.array([[2.0e11, 6.0e-4], [2.0e11, 3.0e-4], [2.0e11, 10.0e-4]])
bc = np.array([1, 2, 3, 4, 7, 8])
```

All three bars meet in the node with dofs 5 and 6. The other nodes are supports.

## One element

`disp_matrix` shows a matrix with dof numbers on both sides. For an element, give its row in `edof`:

``` Python
Ke = cfc.bar2e(ex[2], ey[2], ep[2])
cfu.disp_matrix(Ke, dofs=edof[2])
```

```
10^6 x    3    4    5    6
     3   64  -48  -64   48
     4  -48   36   48  -36
     5  -64   48   64  -48
     6   48  -36  -48   36
```

The dof numbers say where each number is added in `K`. The number 48 in row 4 and column 5 is added in row 4
and column 5 in `K`.

## One element at a time

This is the usual element loop, with one more line. With `mark`, `disp_matrix` marks the numbers in `K` that
the element was added to:

``` Python
K = np.zeros((8, 8))
for i in range(3):
    Ke = cfc.bar2e(ex[i], ey[i], ep[i])
    K = cfc.assem(edof[i], K, Ke)
    cfu.disp_matrix(K, mark=edof[i])
```

![K after each of the three elements](images/assembly_steps.png)

A script writes brackets around the numbers instead of a blue color.

The marks are on the rows and columns in `edof[i]`. Look at row 5 and column 5: the first bar gives 75, the second
gives 0 and the third adds 64, so the sum is 139. Numbers are added together where the elements have the same
dofs. That is how the bars are connected to each other.

In Python the first row has number 0, so dof 5 is in `K[4, 4]`. `assem` takes care of this. What it does can be
written with two loops:

``` Python
K = np.zeros((8, 8))
for dofs, elx, ely, elp in zip(edof, ex, ey, ep):
    Ke = cfc.bar2e(elx, ely, elp)
    for i in range(4):
        for j in range(4):
            K[dofs[i] - 1, dofs[j] - 1] += Ke[i, j]
```

## Loads and supports

`f` is shown to the right of `K`. With `bc`, the rows and columns of the prescribed dofs are gray in a
notebook. The white part is the system of equations that is solved, here two equations for the displacements in
dofs 5 and 6:

``` Python
f = np.zeros((8, 1))
f[5] = -80e3

cfu.disp_matrix(K, f=f, bc=bc)

a, r = cfc.solveq(K, f, bc)
```

![K and f, where the rows and columns of the supports are gray](images/assembly_system.png)

If the elements have loads, `K, f = cfc.assem(edof[i], K, Ke, f, fe)` adds `fe` to `f` in the same way.
`cfu.disp_matrix(K, mark=edof[i], f=f)` then marks the numbers in both.

## With a slider

In a notebook a slider can add the elements one at a time. Place the assembly in a function that adds the first
`n` elements:

``` Python
from ipywidgets import interact


def assemble(n):
    K = np.zeros((8, 8))
    for i in range(n):
        Ke = cfc.bar2e(ex[i], ey[i], ep[i])
        K = cfc.assem(edof[i], K, Ke)
    return K


def show_element(n=1):
    cfu.disp_matrix(assemble(n), mark=edof[n - 1])


interact(show_element, n=(1, 3));
```

[Parameter Studies](parameter_studies.md) describes how sliders are used.

`assem` changes the matrix `K` that it is given. If you save the steps in a list, save copies:
`steps.append(K.copy())`. Otherwise all steps in the list show the finished matrix.

## A larger mesh

`disp_matrix` shows at most 20 rows. `draw_matrix` draws where the values are in a matrix of any size, and
marks an element in the same way. Here the first 8 of 15 elements for heat flow have been added:

``` Python
import calfem.structured as cfst
import calfem.vis_mpl as cfv

coords, edof, dofs, bdofs, _ = cfst.rect_mesh(np.linspace(0, 5, 6), np.linspace(0, 3, 4),
                                              dofs_per_node=1)
ex, ey = cfc.coordxtr(edof, coords, dofs)

K = np.zeros((dofs.size, dofs.size))
for i in range(8):
    Ke = cfc.flw2i4e(ex[i], ey[i], [1, 2], np.eye(2))
    K = cfc.assem(edof[i], K, Ke)

cfv.figure(fig_size=(9, 4))
cfv.subplot(1, 2, 1)
cfv.draw_mesh(coords, edof, 1, 3)
cfv.draw_dof_numbers(coords, dofs)
cfv.plt.fill(ex[7], ey[7], color="#257de0", alpha=0.5)
cfv.title("Element 8")

cfv.subplot(1, 2, 2)
cfv.draw_matrix(K, mark=edof[7])
cfv.title("K after element 8")
cfv.show_and_wait()
```

![Element 8 in the mesh, and the values in K that it is added to](images/assembly_mesh.png)

## Example

`examples/exs_bar2_assembly.ipynb` is a notebook with the truss and the mesh on this page, with sliders.
