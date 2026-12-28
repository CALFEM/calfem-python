# Display of matrices, meshes and results in notebooks (track 3.2)

Decided and implemented in December 2026. The changes for users are in
[the migration guide](../docs/migration_4.md).

This is a working document for developers and is not part of the published
documentation.

## Purpose

A student who writes `K` last in a cell gets numbers without dof numbers, split over several lines.
The questions are: which dofs does this row belong to, what does this element add to `K`, and which
part is left when the supports are given? The display should answer them, in the same way in a notebook
and in a script.

## What happened before the changes

Tested in real Jupyter kernels with IPython 8.0 and 9.19:

| | Result |
| --- | --- |
| `disp`, `disp_h1`, `disp_h2`, `disp_par` and others, **with IPython 9** | **`NameError: name 'HTML' is not defined`**. Also in the published 3.6.18 |
| `examples/exs_beam1.ipynb` and `exs_beam2.ipynb` with IPython 9 | Stop with that error |
| Colab and JupyterLite | Not recognised as notebooks, according to their source code. The student gets plain text |
| `disp_array(a, fmt=".1f")` in a notebook | `fmt` is ignored. It is always `.4e` |
| The install cell in `exs_beam1.ipynb` and `exs_beam2.ipynb` | An error when CALFEM is **not** installed, which is when it is needed |
| `disp_par("text")` in a script | Writes `msg` instead of the text |
| `disp_array(K)` for a sparse `K` | An error from `tabulate` |
| `K` last in a cell, sparse | Type, size and number of values, but no values |
| A geometry last in a cell | `<calfem.geometry.Geometry at 0x16ff9d32120>` |
| Plotly: `cfv.draw_mesh(...)` last in a cell | The figure is shown, and **shown again** by the next `show()` |
| Plotly: `cfv.show()` last in a cell | Also writes `[]` |
| Matplotlib: `cfv.show_and_wait()` last in a cell | Works |

The examples call `disp_array` 68 times. It is the function that students know.

The first row comes from an import from `IPython.core.display`, which IPython 9 does not have. The
library then behaves as if IPython is not installed.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. Functions: `disp_matrix(K)` | Plain NumPy arrays. The student sees what is called. Also works in scripts | One more line to write |
| B. An array class that displays itself | `K` last in a cell is enough | Breaks the rule that functions return plain `ndarray`. Unclear what happens after `K[:4, :4]` or `2*K` |
| C. Change how the notebook displays all arrays | `K` last in a cell is enough | Changes arrays that have nothing to do with CALFEM. Hidden |

## Prototype

![Element matrix, global matrix with supports, results and a summary of a mesh](images/notebook_display.png)

- `disp_matrix` has the dof numbers on both sides, and one common factor. Zeros are pale.
- With `dofs=edof[2]`, the element matrix shows **where its values go in `K`**. Compare with the
  second matrix, where all three elements are added.
- With `bc`, the rows and columns for the prescribed dofs are gray. The white part is the system that is
  solved.
- `disp_matrix` also takes a sparse matrix, or a part of one.
- `disp_mesh` counts what is in the five mesh arrays. A wrong `dofs_per_node`, a marker without nodes or
  a model in the wrong unit is seen before solving.

A script writes the same thing as text:

```
10^6 x    3    4    5    6
     3   64  -48  -64   48
     4  -48   36   48  -36
     5  -64   48   64  -48
     6   48  -36  -48   36
```

A large matrix can not be read as numbers. `draw_matrix` shows where the values are, which also shows
why `K` is stored as a sparse matrix:

![Places in K that are not zero, for 15 and 800 elements](images/notebook_matrix.png)

A table with 5000 rows adds 0.9 MB to the notebook. The longest table in the examples `exs_` and `exn_`
has 21 rows.

The prototype gave both text and a table with IPython 8.0 and 9.19. The notebook then chooses the
table, so CALFEM does not need to know which kind of notebook it is. A correction for the Plotly
figures that are shown twice was also tested.

## Functions

```python
cfu.disp_matrix(A, dofs=None, bc=None, digits=4)
cfu.disp_array(a, headers, number="dof", max_rows=100)   # new arguments: number, max_rows
cfu.disp_mesh(coords, edof, dofs, bdofs, element_markers)
cfv.draw_matrix(K)                                    # vis_mpl and vis_plotly
```

## Decisions

All suggestions were accepted.

1. **The error with IPython 9?** Suggestion: correct it now on `maint/3.6`, together with
   Colab and JupyterLite, `fmt` and `disp_par`, carry it forward to `develop`, and release 3.6.19. It
   stops course notebooks today.
2. **Functions or automatic display?** Suggestion: A, functions.
3. **`disp_matrix` as above?** Suggestion: yes, in `calfem.utils`, for square matrices such as `Ke` and
   `K`. Other arrays use `disp_array`.
4. **Large matrices?** Suggestion: `disp_matrix` raises a `ValueError` above 20 dofs, which names
   `draw_matrix` and `K[:10, :10]`. `draw_matrix` is in both `vis_mpl` and `vis_plotly`.
5. **Results?** Suggestion: only the argument `number` in `disp_array`, a first column that starts with 1.
   `disp_array(np.hstack((a, f, r)), ["a", "f", "r"], number="dof")` shows the vectors together, and
   `number="element"` works for `es`. No new function for each kind of result.
6. **Long tables?** Suggestion: `disp_array` shows the first and last 25 rows of more than 100, with a
   line that says so. `max_rows=None` shows all.
7. **Meshes?** Suggestion: `disp_mesh`, only a table. The figure is still drawn with `draw_mesh` and
   `draw_boundary_markers`, which the student chooses.
8. **`Geometry` and `GmshMesh` last in a cell?** Suggestion: one line of text, for example
   `Geometry with 4 points, 4 curves and 1 surface`. No figure.
9. **Plotly figures that are shown twice?** Suggestion: a figure that the notebook has shown is not shown
   again by `show()`, and `show()` no longer writes `[]` in a notebook.
10. **The numbers of the elements, K and f during assembly, step by step?** Suggestion: not here. That is
    3.4, which can use `disp_matrix`.

## Work

All steps are finished:

1. Correct the errors on `maint/3.6` and `develop`, with a test in a real kernel. The test needs
   `ipykernel` and `nbclient`, which are added to the group `test`. It also runs the notebooks
   `exs_beam1` and `exs_beam2`. The display functions send both text and HTML, so that programs that can
   not show HTML choose the text.
2. `disp_matrix`, and `number` and `max_rows` in `disp_array`.
3. `disp_mesh`, and the text for `Geometry` and `GmshMesh`.
4. `draw_matrix` in `vis_mpl` and `vis_plotly`. The figures in Plotly that are shown twice.
5. Use the functions in `exs_spring.py`, `exs_bar2.py` and the notebooks for `exs_beam1` and `exs_beam2`. Update
   `migration_4.md`.

What was learned:

- `draw_matrix` in Matplotlib drew nothing for a large matrix in some sizes of the figure. Squares of about
  one pixel were moved to whole pixels and disappeared (`snap=False`).
- Up to 100 dofs, `draw_matrix` in Plotly draws a `Heatmap`, where the squares follow the size of the figure.
  Above that it draws points, because a `Heatmap` stores all zeros.
- A Plotly figure that the notebook has shown is shown again by `show()` if it has changed since. It could
  not just be forgotten: a title that is added in the next cell would not be seen.
- `exm_stress_2d.py`, `exm_stress_2d_2.py` and `exm_stress_2d_materials.py` use `max_rows=None`, because the
  tests compare all values.

Tests: `tests/test_display.py`, `tests/test_notebook.py` and the examples in the docstrings.

Not included: sliders (3.3), step-through assembly (3.4), and new course notebooks (3.5). JupyterLite and
Colab have only been checked in their source code. They are tried in 3.5.
