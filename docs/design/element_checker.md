# Template and checker for own elements (track 1.4)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A student who writes an element often gets a matrix that looks right but is wrong.
The template gives them a place to start, and the checker tells them if the matrix
behaves like an element. Neither of them writes the element.

## Checker

```python
import calfem.check as cfck

cfck.check_element(Ke, ex, ey, D, t)
```

The argument is the finished matrix, not the student's function. The student calls
their own function, sees `Ke`, and can use any names and arguments. For a solid
element the call is `check_element(Ke, ex, ey, D, ez=ez)`.

The number of dofs per node decides the type: one is heat flow, and two in 2D or
three in 3D is a solid. Other elements, such as beams and plates, raise a
`ValueError`. In 2D, `D` for a solid element is 3x3, without sigz.

### What it checks

| Check | Must be true | Heat flow | Solid in 2D |
| --- | --- | --- | --- |
| Symmetry | `Ke = Ke.T`, if `D` is symmetric | | |
| No forces | `Ke @ a = 0` when nothing is deformed | Same temperature in all nodes | Two translations and one rotation |
| Sign | No negative eigenvalues | | |
| Stiffness | No other `a` than those above gives zero forces | 1 zero eigenvalue | 3 zero eigenvalues |
| Known solution | `a.T @ Ke @ a` is correct for a linear field | Constant gradient, `D*t*A` | Constant strain, `D*t*A` |

A solid element in 3D has six rigid body motions.

### What the checks find

Typical mistakes in a heat flow element and a plane stress element with 4 nodes. The
element is skewed and has the thickness 0.5:

| Mistake | Heat flow | Plane stress |
| --- | --- | --- |
| `inv(JT)` left out, or `JT` not inverted | Known solution | No forces, known solution |
| `JT` transposed | Known solution | No forces, known solution |
| Wrong sign in `dNr` | No forces | No forces |
| `detJ` or `t` left out | Known solution | Known solution |
| `=` instead of `+=` | Stiffness, known solution | Stiffness, known solution |
| Rows for `gamxy` mixed up in `B` | | Stiffness, known solution |
| Too few Gauss points, `ir=1` | Stiffness | Stiffness |
| Nodes numbered clockwise | Sign, known solution | Sign, known solution |
| `w` left out, `ir=3` | Known solution | Known solution |
| `w` left out, `ir=2` | **Not found** | **Not found** |

Two things follow:

- **The known solution is the most important check.** For heat flow it is the only one
  that finds errors in `JT` and `detJ`. It needs `D` and `t`, so these arguments
  are not optional in 2D.
- **The choice of test element matters.** On a square with side 2 and thickness 1, the
  mistakes with `JT`, `detJ`, `t` and `w` are not found at all, because `JT` is the
  unit matrix and `detJ`, `t` and `w` are 1. This is a natural first choice for a
  student. On other rectangles a transposed `JT` is still not found. The checker
  says so when the element is a rectangle or `t` is 1.

With `ir=2` all weights are 1, so no check of `Ke` can find a missing `w`. The
template and the documentation tell the student to test with `ir=3` too.

All CALFEM elements of these types pass all checks. `tests/test_check.py` contains the
CALFEM elements and every row in the table.

### What it prints

One line per check. A failed check says what was found, what it means and where to
look, but not how the line should be written:

```text
Heat flow element with 4 nodes
  ok     Ke is symmetric
  ok     The same temperature in all nodes gives no heat flow
  ok     No negative eigenvalues
  ok     All other temperatures give a heat flow
  WRONG  Known solution
         T = x should give a.T @ Ke @ a = 10, but gives 8.
         Look at B, detJ, the thickness and the weights.
```

This is the skewed element with `detJ` left out. `check_element` returns `True` if
everything is ok, otherwise `False`, so that it can be used in a test or for
grading.

## Template

A script, `examples/exs_own_element.py`, with a 4 node heat flow element where the
student fills in the important lines:

```python
for xsi, eta, w in cfc.gauss_points(ir, dim=2):
    N, dNr = cfc.shape2i4(xsi, eta)

    # Write: the Jacobian JT and its determinant detJ

    # Write: B, the derivatives of N with respect to x and y

    # Write: add the contribution of this Gauss point to Ke
```

The script then calls the checker with a skewed element, with `ir` 2 and 3. It runs
from the start: with nothing filled in, the checker says that `Ke` is zero. The complete element is on the page
[Writing your own element](../docs/own_element.md).

## Decisions

### 1. How much should the messages say?

**Where to look, not what to write.** "Look at B, detJ, the thickness and
the weights" leaves the thinking to the student. The alternative is to only say which
check failed, which suits an examination better.

### 2. Template with gaps or a complete element?

**With gaps.** The complete element is already in the documentation. A
teacher who does not want that can link to the template alone.

### 3. Where should the checker be?

**A new module, `calfem.check`.** `check_model` in 4.2 belongs in the same
place. `calfem.core` then only contains what is needed to calculate.

### 4. Which elements?

**Heat flow and solid elements in 2D and 3D.** The known solution needs
the area or volume, which the checker can calculate for the node numbers that CALFEM
has: 3, 4 and 8 in 2D, and 8 in 3D. Beams and plates have other rigid body motions
and are left until a course needs them.

The checker only looks at `Ke`. How to check `fe` and `Ce` with a sum is shown in the
documentation.
