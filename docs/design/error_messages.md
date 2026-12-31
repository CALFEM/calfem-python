# Specific error messages (track 4.1)

Agreed, December 2026. The solvers and the functions around them are implemented, see the work list.

This is a working document for developers and is not part of the published
documentation.

## Purpose

When a student makes a mistake, the message should say what is wrong, in the terms that the student uses: the
argument, the dof, the marker. It should come from the line with the mistake, and not from a later one.

`assem`, `boundary_edof`, `disp_matrix` and the Gauss points already work like this. This step does the same for the rest
of what a student calls in an ordinary script.

## What happens today

About 90 common mistakes were tried on `develop`. The worst ones give no error at all, and the script continues with wrong numbers:

| Mistake | Result today |
| --- | --- |
| A plate that can rotate, since too few dofs are prescribed | Displacements of 10^8 m, no error |
| The same in `spsolveq`, with a dof that no element uses | `nan` everywhere, and a warning from SciPy |
| `bc` has dof 0 | The last dof is prescribed instead |
| `edof` has dof 0 in `extract_ed` | The value of the last dof is returned |
| `bc` has the same dof twice, with different values | The last value is used |
| `apply_force` with a marker that does not exist | Prints a line, and there is no load |
| `bar2e`, `beam2e` with both nodes in the same place | `nan` in `Ke` |
| `hooke(1, E, 30)`, Poisson's ratio in percent | A matrix with negative stiffness |
| `edof` with too few dofs in `coordxtr` | Prints a warning, and all coordinates are wrong |

Others stop, but with a message that does not help:

| Mistake | Message today |
| --- | --- |
| `solveq(K, f, [1, 2])`, a list | `'list' object has no attribute 'shape'` |
| `bc` from `apply_bc_node(0, dofs, [], [])` | `arrays used as indices must be of integer (or boolean) type` |
| `bc` with two columns, as in MATLAB | `Cross index must be 1 dimensional` |
| `f` with one dimension | `shape mismatch: value array of shape (9,1) could not be broadcast ...` |
| A sparse `K` in `solveq` | `0-dimensional array given. Array must be at least two-dimensional` |
| `beam2e` with `ep = [E, A]` | `not enough values to unpack (expected 3, got 2)` |
| `D` with the wrong size | `matmul: Input operand 1 has a mismatch in its core dimension 0 ...` |
| `ed` with the wrong size | `cannot reshape array of size 4 into shape (6,1)` |
| A dof in `edof` that is not in `dofs`, in `coordxtr` | `KeyError: -5025995458930630658` |
| `apply_bc` with a marker that does not exist | Prints a line, then `cannot unpack non-iterable NoneType object` |

## The new messages

``` text
solveq:   The structure can move without resistance: 147 of 292 free dofs can move, for
          example dofs 2, 4, 6, 8. Check that enough dofs are prescribed, and that the
          elements are connected
solveq:   Dof 7 has no stiffness. Check that an element in edof uses it, or prescribe it
solveq:   bcPrescr has dof 0, but the first dof is 1
solveq:   bcPrescr has dof 3 twice, with the values 0 and 0.5
solveq:   K is a sparse matrix. Use spsolveq
beam2e:   ep must have 3 values, E, A, I, but has 2
plante:   D must have the shape (3, 3) or (4, 4) or (6, 6), but has the shape (2, 2)
beam2s:   ed must have 6 values, but has 4
bar2e:    The length of the element is zero, since both nodes have the same coordinates
coordxtr: Element 4 in edof (row 3) has the dofs 7, 8, which are not a node in dofs
apply_bc: The marker 'lft' is not in boundaryDofs, which has the markers 'left', 'right'
```

## A structure that can move

This is the most important message, and the only one that is difficult. NumPy finds that `K` is singular only when the
numbers happen to cancel exactly, which they seldom do for a real mesh.

The proposal is to look at the reciprocal condition number of the free part of `K`, after each row and column has been scaled with the
square root of the diagonal. It is zero, apart from rounding, for a structure that can move.
The limit is the rounding error of a number, 2.2e-16. It was tried on 40 models:

| | Reciprocal condition number |
| --- | --- |
| Models that are held: plates, slender plates, almost incompressible, springs with 1 and 10^12, a penalty of 10^15 | 1e-13 or larger, except springs in turn, 1.7e-14 |
| A cantilever with 3000 beam elements | 1.3e-15 |
| Models that can move: rigid motion, mechanisms, hourglass modes, a loose dof | 6e-17 or smaller |

Without the scaling, the model with the penalty would have been taken for a structure that can move.

The margin is a factor 6 on one side and 4 on the other. A model with many more beam elements in a row than 3000 could be stopped even if it is held.
In that model the solution has already lost almost all its digits.

The dofs in the message come from the motion that needs the smallest force. In the tests it found the right dofs: the loose dof,
the y-direction of a plate without support in y, and the four dofs in the upper nodes of a truss without a diagonal.

**Cost**, for a plate, in milliseconds:

| Dofs | `solveq` | without check | `spsolveq` | without check |
| --- | --- | --- | --- | --- |
| 294 | 3 | 1 | 3 | 2 |
| 2 074 | 270 | 110 | 19 | 10 |
| 4 050 | 1 200 | 560 | 37 | 19 |
| 6 262 | | | 59 | 35 |
| 24 522 | | | 360 | 220 |

`check=False` skips this check, but not the checks of the input, which take little time. The element functions that call `solveq` for
each element use it.

## The code must still be readable

The element functions are read by students, so the checks must not hide the calculation. The lines that read the input are changed:

``` Python
E, A, I = ep                         # today
E, A, I = _values(ep, "ep", "E, A, I")    # 4.0
```

All checks together take about 6 microseconds in `bar2e` and `beam2e`, which now take 18 and 24.
The plane elements take about as long as before.

`flw2te`, `platre` and the elements in 3D still use the first value in `ep` and ignore the others, since scripts
use the same `ep` for several elements.

In `solveq` the steps stay as they are, with one line before them that checks the input and one that checks that the
structure is held. The code for the checks and the messages is in helper functions with names that start with `_`.

## Decisions

1. **Which functions?** `solveq`, `spsolveq`, `eigen`, `statcon`, `extract_ed`, `coordxtr`, `hooke`, all element functions, and
   `apply_bc...` and `apply_force...`. Not the time stepping, the visualisation or the Qt editor.
2. **What is raised?** `ValueError`, as for the element functions today. `np.linalg.LinAlgError` for a structure that can move, as
   NumPy does, so that scripts that catch it still work.
3. **Stop or warn when the structure can move?** Stop. The numbers are only rounding errors, and a warning is easily missed in a notebook.
4. **Markers and dimensions that do not exist?** Stop, instead of printing a line. A script that has such a line by mistake
   and works today will stop. Goes in `migration_4.md`.
5. **Accept more input?** Yes, for `bc`: lists, one column, and whole numbers stored as floats, which `apply_bc_node(0, dofs, [], [])` returns.
   `f` may have one dimension. `a` and `r` are still columns.
6. **The same dof twice in `bc`?** Accepted if the values are the same, otherwise an error. `apply_bc` still keeps the first value
   when two boundaries meet in a corner, and its documentation will say so.
7. **`solveq(K, f)` without `bc`?** Still returns only `a`, as today. No example uses it.
8. **Errors in `geometry.py` and `mesh.py`?** Where they raise `Exception`, raise `ValueError` with the same text. Otherwise unchanged.
9. **Translate the messages?** No, English only.
10. **`maint/3.6`?** Nothing. Scripts that run there should continue to do so.

## What can not be found here

Input with the right size but the wrong content gives no error: `ep = [E, I, A]`, units that do not agree, or an `edof` with the
element number in the first column, as in MATLAB. `assem` finds the last one, since `Ke` does not fit. The others belong to
`check_model` (4.2).

## Work list

- [x] Helper functions, and the messages in `solveq` and `spsolveq`
- [x] The test for a structure that can move, with `check=False` to skip it (`tests/test_solveq.py`)
- [x] `extract_ed`, `coordxtr`, `eigen`, `statcon`, `hooke`
- [x] Element functions: `ep`, `D`, `ed`, `eq`, coordinates, zero length
- [ ] `apply_bc...` and `apply_force...`
- [ ] `tests/test_messages.py`: one test for each mistake (done for the functions above)
- [ ] All examples and notebooks give the same results
- [ ] `migration_4.md`, and the table in `element_functions.md`
