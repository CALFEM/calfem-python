# Public shape functions and Gauss points (track 1.3)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## Purpose

Students should be able to write their own isoparametric element without first
typing in shape functions and Gauss points. They still write the loop over the
Gauss points, JT, B and the sums for Ke and fe.

## Functions

Four functions in `calfem.core`:

| Function | Returns |
| --- | --- |
| `gauss_points(ir, dim)` | One row per Gauss point: `[xsi, w]`, `[xsi, eta, w]` or `[xsi, eta, zet, w]` for `dim` 1, 2 or 3 |
| `shape2i4(xsi, eta)` | `N` (1, 4) and `dNr` (2, 4) |
| `shape2i8(xsi, eta)` | `N` (1, 8) and `dNr` (2, 8) |
| `shape3i8(xsi, eta, zet)` | `N` (1, 8) and `dNr` (3, 8) |

`N` contains the shape functions, and `dNr` their derivatives with respect to xsi,
eta and zet. The names follow the elements: `shape2i4` belongs to `flw2i4e` and
`plani4e`, `shape2i8` to `flw2i8e`, and `shape3i8` to `flw3i8e` and `soli8e`.

The functions take one point, not a list of points, so that the loop stays in the
student's code. The Gauss points come in the same order as the rows in `es`, `et`
and `eci`.

## Example

A heat flow element that also gives the capacity matrix `Ce`. `step1` needs a
capacity matrix, but no element function in CALFEM returns one.

```python
ex, ey = [0, 2, 3, 0], [0, 0, 2, 2]
t, k, c, q, ir = 0.5, 4.0, 10.0, 3.0, 2

coords = np.array([ex, ey]).T
D = k*np.eye(2)

Ke = np.zeros((4, 4))
Ce = np.zeros((4, 4))
fe = np.zeros((4, 1))

for xsi, eta, w in cfc.gauss_points(ir, dim=2):
    N, dNr = cfc.shape2i4(xsi, eta)

    JT = dNr @ coords
    detJ = np.linalg.det(JT)
    B = np.linalg.inv(JT) @ dNr

    Ke += B.T @ D @ B * t*detJ*w
    Ce += N.T @ N * c * t*detJ*w
    fe += N.T * q * t*detJ*w
```

`c` is the heat capacity per unit volume. `Ke` and `fe` are equal to the result
of `flw2i4e`, and the terms in `Ce` add up to the heat capacity of the whole element,
`c*t*A = 25`.

## Decisions

### 1. Should the elements in CALFEM use the shape functions?

**No.** The convention for 4.0 is that `N`, `dNr`, `JT` and `B` are
written out in each element, so that a student can read `flw2i4e` from top to bottom
(rule 8 in [element_functions.md](element_functions.md)). The cost is that the same
formulas are in two places. A test compares the shape functions with the elements.

The alternative makes the ten isoparametric functions about 10 lines shorter each,
but the student has to open another function to see `N`.

### 2. Should there be a function for the Jacobian?

**No.** `JT = dNr @ coords` is one line, and it is a step that students
should write. A function would save nothing and hide the step.

Checking that `detJ` is positive belongs to the checker in 1.4.

### 3. Which shape functions?

**Only those of the elements that CALFEM already has.** Others, such as
triangles with 6 nodes, are added with a new element (1.5).

### 4. Where is the theory?

In the CALFEM manual, like for the element functions. The manual has no page for
these functions yet. The docstrings get a link when the page exists.

## Tests and documentation

`tests/test_shape_functions.py` checks that:

- `N` is 1 in its own node and 0 in the others, and that the sum is 1
- `dNr` agrees with numerical derivatives of `N`
- the Gauss points integrate polynomials exactly up to degree `2*ir - 1`
- an element written with the functions gives the same `Ke` and `fe` as `flw2i4e`,
  `flw2i8e`, `flw3i8e`, `plani4e` and `soli8e`

The page [Writing your own element](../docs/own_element.md) contains the example. Its
code is run by the tests. It is the starting point for the template in 1.4.
