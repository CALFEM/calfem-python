# Assembly step by step (track 3.4)

Agreed and implemented December 2026. This is the record of what was chosen and why. The page for users is
`docs/docs/assembly.md`.

This is a working document for developers and is not part of the published
documentation.

## Purpose

`cfc.assem(edof[i], K, Ke)` is the step in the finite element method that is hardest to see. A student
should be able to stop after each element and see where the numbers in `Ke` went, and where two elements
add to the same number. The loop must still be the student's own.

## What can be done today

`disp_matrix(Ke, dofs=edof[i])` shows the element matrix with its dof numbers, and `disp_matrix(K)` shows
the result. The student has to find the element in `K` by comparing dof numbers. `f` is shown in a table of
its own, so `K` and `f` are never seen together as a system of equations.

## Solution

Two new arguments, `mark` and `f`, in `disp_matrix`:

```python
K = np.zeros((8, 8))
for i in range(3):
    Ke = cfc.bar2e(ex[i], ey[i], ep[i])
    K = cfc.assem(edof[i], K, Ke)
    cfu.disp_matrix(K, mark=edof[i])

cfu.disp_matrix(K, f=f, bc=bc)
```

![K after each of the three elements in a truss, and K and f with the supports in gray](images/assembly_steps.png)

The blue numbers have both their row and their column in `mark`. That is the rule for assembly: the number for
dofs 5 and 6 in `Ke` is added in row 5 and column 6 in `K`. In dofs 5 and 6 all three elements meet.

A script writes brackets instead of a color:

```
10^6 x     1      2      3      4      5      6      7      8
     1    75      0      0      0    -75      0      0      0
     2     0      0      0      0      0      0      0      0
     3     0      0    [64]  [-48]  [-64]   [48]     0      0
     4     0      0   [-48]   [36]   [48]  [-36]     0      0
     5   -75      0   [-64]   [48]  [139]  [-48]     0      0
     6     0      0    [48]  [-36]  [-48]   [86]     0    -50
     7     0      0      0      0      0      0      0      0
     8     0      0      0      0      0    -50      0     50
```

**With a slider.** The assembly is a function of the number of elements, in the same way as in 3.3:

```python
def assemble(n):
    K = np.zeros((8, 8))
    for i in range(n):
        Ke = cfc.bar2e(ex[i], ey[i], ep[i])
        K = cfc.assem(edof[i], K, Ke)
    return K

def show(n=1):
    cfu.disp_matrix(assemble(n), mark=edof[n - 1])

interact(show, n=(1, 3));
```

**A larger mesh.** `draw_matrix` gets the same argument. Next to the mesh, the figure shows which element
gives which places in `K`:

![Element 8 in a mesh, and its places in K](images/assembly_mesh.png)

## What was found

The slider was tested in real kernels, with IPython 8.0 and ipywidgets 7.7, and with IPython 9.19 and
ipywidgets 8.1. In JupyterLab 4.7, in Chrome, it was moved with the keyboard. The table stays in place when
all columns have the same smallest width. JupyterLite, Colab and VS Code have not been tested.

Before the change, `assem` was called with input that a student could give by mistake:

| Input | Result |
| --- | --- |
| **Dof 0 in `edof`**, a common mistake in Python | **No error.** The element is added to the last dof |
| `Ke` is one number, or has the wrong shape (1, n) | **No error.** The same numbers are added to several rows |
| `K` has integers | **No error.** The decimals are lost |
| **`K` is `csr_matrix` or `csc_matrix`**, and the result is not assigned to `K` | **No error, and `K` is still empty.** The other types are changed in place |
| `fe` but no `f` | No error. The load is ignored |
| A dof that is larger than `K` | An error about index and axis |
| `edof[i]` as a list | `AttributeError: 'list' object has no attribute 'ndim'` |
| `f` (n, 1) and `fe` with one dimension | An error about broadcasting |
| `K` sparse, and `f` (n, 1) with `fe` (m, 1), **the normal shapes** | **An error about broadcasting.** A load on the elements can not be used with a sparse `K` |

Steps that are saved in a list must be copied, `steps.append(K.copy())`. Otherwise all of them show the
finished `K`, since `assem` changes `K` in place. `assemble(n)` does not have this problem.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. Arguments `mark` and `f` in `disp_matrix` | The loop is untouched. Works in scripts, notebooks and with sliders. Nothing new to learn | The student writes one line in the loop |
| B. A function that shows all steps, `show_assembly(edof, Ke_all)` | One line gives everything | Hides the loop, which is what should be seen |
| C. `assem(..., show=True)` | Short | Mixes calculation and display. It is close to the trace mode in 4.3 |
| D. An animation | Looks good | The student can not stop and compare. Hard to use in a report |

## Decisions

1. **How are the steps shown?** Suggestion: A. No new functions.
2. **`mark`?** Suggestion: the dofs of the element, `mark=edof[i]`, in `disp_matrix` in `calfem.utils`, and in
   `draw_matrix` in both `vis_mpl` and `vis_plotly`. `ValueError` for a dof that is not in the matrix. Blue in
   notebooks and brackets in scripts.
3. **`f` in `disp_matrix`?** Suggestion: yes, as a column to the right with its own common factor. With `bc` the
   white part is then the system of equations that is solved. It also shows `Ke` and `fe` together.
4. **Mark what was added, or the new value?** Suggestion: the new value, as above. `Ke` can be shown on
   the line before.
5. **Slider?** Suggestion: only the description above, with `interact`.
6. **Mistakes in `assem`?** Suggestion: correct them here, in `develop`. Accept lists and the shapes of `fe`
   above, also when `K` is sparse. Raise `ValueError` that names the argument for dofs less than 1 or larger than `K`,
   for `Ke` and `fe` of the wrong size, for `K` with integers, and for `fe` without `f`. The docstring says
   when `K` must be assigned. Scripts with these mistakes stop in 4.0, which is noted in the migration guide.
7. **`assem` on `maint/3.6`?** Suggestion: correct only the sparse `K` with `f` and `fe`, which never works
   there either. The new errors could stop scripts in courses that run today, so they are only for 4.0.
8. **Documentation?** Suggestion: a page "Assembly Step by Step" with the truss above, from `edof` to
   the system with supports.
9. **Examples?** Suggestion: one notebook, `exs_bar2_assembly.ipynb`, with the truss in `exs_bar2.py`, a slider,
   and the mesh with `draw_matrix`. `exs_spring.py` gets `mark` in its three steps.

## Done

1. Correct sparse `K` with `f` and `fe` in `assem`, with a test, on `maint/3.6` and `develop`.
2. `assem`: input and errors, with tests. The code for sparse and dense matrices became one loop that can be read,
   `K[dofs[i], dofs[j]] += Ke[i, j]`, see below.
3. `mark` and `f` in `disp_matrix`, and `mark` in `draw_matrix`, with tests and the migration guide.
4. The page and the notebook. Their code is run by the tests, and the sliders are moved in a real kernel.

Found during the work:

- **A dof that occurs twice in an element**, as in a quadrilateral with two corners in the same node, was added
  only once with a dense `K`, but twice with a sparse `K`. Both are now added.
- **`f` with integers** also raises `ValueError`, since decimals are lost there in the same way as in `K`.
- **Time.** The two loops take 40 microseconds for an element with 8 dofs and 0.3 ms with 24 dofs, for a dense
  `K`. It was 0.02 and 0.03 ms. `plani4e` takes 0.2 ms and `soli8e` 0.7 ms, so the element matrices still take
  most of the time. A sparse `K` takes the same time as before.

Not included: checks of the whole model, such as dofs without stiffness (4.2), and a trace of assembly and
solving (4.3).
