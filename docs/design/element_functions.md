# Element functions today (track 0.3)

Arguments and return values of the 50 element functions in `calfem.core`, as a
basis for choosing one convention for 4.0. The shapes were measured by calling
each function in version 4.0.0.dev0, not taken from the docstrings. Functions
that follow the new convention are marked "Done".

This is a working document for developers and is not part of the published
documentation.

## Main findings

1. **Done: all functions return arrays.** `hooke`, `flw2te`, `plani4e` and
   `platre` used to return `MatrixCompat`, where `*` is the matrix product.
2. **Done: `plani4e` returns only `Ke` when `eq` is left out,** like all other
   functions with an optional load. It used to return `(Ke, fe)`.
3. **Done: `fe` is always a column.** `plante` used to return a row (1, 6), and
   `plantf` a vector (6,) for plane stress.
4. **Done: `soli8s` returns `(es, et, eci)`,** stress first like all other
   functions and MATLAB CALFEM. It used to return strain first.
5. **Done: stresses always have one row for each evaluation point,** `(1, 3)`
   from `plants` and `planqs`, `(n_gauss, 3)` from `plani4s`. `planqs` and
   `flw2qs` used to return `(3,)` and `(2,)`.
6. **Done: all functions accept lists.** `flw2qs`, `flw2i4s`, `flw2i8s`, `beam3e`,
   `spring1s` and the section force functions used to need arrays.
7. **Done: invalid `ptype`, `ir`, `ep` and `eq` raise `ValueError`.** Some functions
   used to return `None` or print a message.

`assem` accepts all these variants of `Ke` and `fe`. The differences show when
students print, compare or calculate with the results.

## Stiffness functions

`n` is the number of element dofs. "Standard" means: returns `Ke` (n, n) without
`eq`, and `(Ke, fe)` with `fe` (n, 1) when `eq` is given, all as `ndarray`.

| Function | Arguments | ep | eq | n | Returns |
| --- | --- | --- | --- | --- | --- |
| `spring1e` | `ep` | `k` or `[k]` | none | 2 | `Ke` |
| `bar1e` | `ex, ep, eq` | `[E, A]` | `[qX]` | 2 | Standard |
| `bar1we` | `ex, ep, eq` | `[E, A, kX]` | `[qX]` | 2 | Standard |
| `bar2e` | `ex, ey, ep, eq` | `[E, A]` | `[qX]` | 4 | Standard |
| `bar2ge` | `ex, ey, ep, QX` | `[E, A]` | none | 4 | `Ke` |
| `bar3e` | `ex, ey, ez, ep, eq` | `[E, A]` | `[qX]` | 6 | Standard |
| `beam1e` | `ex, ep, eq` | `[E, I]` | `[qY]` | 4 | Standard |
| `beam1we` | `ex, ep, eq` | `[E, I, kY]` | `[qY]` | 4 | Standard |
| `beam2e` | `ex, ey, ep, eq` | `[E, A, I]` | `[qX, qY]` | 6 | Standard |
| `beam2we` | `ex, ey, ep, eq` | `[E, A, I, kX, kY]` | `[qX, qY]` | 6 | Standard |
| `beam2te` | `ex, ey, ep, eq` | `[E, G, A, I, ks]` | `[qX, qY]` | 6 | Standard |
| `beam2ge` | `ex, ey, ep, QX, eq` | `[E, A, I]` | `[qY]` | 6 | Standard |
| `beam2gxe` | `ex, ey, ep, QX, eq` | `[E, A, I]` | `[qY]` | 6 | Standard |
| `beam2de` | `ex, ey, ep` | `[E, A, I, m]` or `[E, A, I, m, a, b]` | none | 6 | `(Ke, Me)`, or `(Ke, Me, Ce)` with `a, b` |
| `beam3e` | `ex, ey, ez, eo, ep, eq` | `[E, G, A, Iy, Iz, Kv]` | `[qX, qY, qZ, qW]` | 12 | Standard |
| `flw2te` | `ex, ey, ep, D, eq` | `[t]` | `q` or `[q]` | 3 | Standard |
| `flw2qe` | `ex, ey, ep, D, eq` | `[t]` | `q` or `[q]` | 4 | Standard |
| `flw2i4e` | `ex, ey, ep, D, eq` | `[t, ir]` | `q` or `[q]` | 4 | Standard |
| `flw2i8e` | `ex, ey, ep, D, eq` | `[t, ir]` | `q` or `[q]` | 8 | Standard |
| `flw3i8e` | `ex, ey, ez, ep, D, eq` | `[ir]` | `q` or `[q]` | 8 | Standard |
| `plante` | `ex, ey, ep, D, eq` | `[ptype, t]` | `[bx, by]` | 6 | Standard |
| `planqe` | `ex, ey, ep, D, eq` | `[ptype, t]` | `[bx, by]` | 8 | Standard |
| `plani4e` | `ex, ey, ep, D, eq` | `[ptype, t, ir]` | `[bx, by]` | 8 | Standard |
| `platre` | `ex, ey, ep, D, eq` | `[t]` | `qz` or `[qz]` | 12 | Standard |
| `soli8e` | `ex, ey, ez, ep, D, eq` | `[ir]` | `[bx, by, bz]` | 24 | Standard |

A load with one value can be a number or a list: `eq=5.0` or `eq=[5.0]`. More
values raise a `ValueError`.

## Section force functions

These return `es` alone, or `(es, edi, eci)` when `nep` is given. `es` has one
row for each evaluation point, two rows by default. `eci` is (nep, 1).

| Function | Arguments | Columns in es | Columns in edi | Returns |
| --- | --- | --- | --- | --- |
| `spring1s` | `ep, ed` | | | A number. `ep` is `k` or `[k]` |
| `bar1s` | `ex, ep, ed, eq, nep` | 1 | 1 | Standard |
| `bar1ws` | `ex, ep, ed, eq, nep` | 1 | 1 | Standard |
| `bar2s` | `ex, ey, ep, ed, eq, nep` | 1 | 1 | Standard |
| `bar2gs` | `ex, ey, ep, ed, nep` | 1 | 1 | `(es, QX)` or `(es, QX, edi, eci)`. **`QX` is an array (1,)** |
| `bar3s` | `ex, ey, ez, ep, ed, eq, nep` | 1 | 1 | Standard |
| `beam1s` | `ex, ep, ed, eq, nep` | 2 | 1 | Standard |
| `beam1ws` | `ex, ep, ed, eq, nep` | 2 | 1 | Standard |
| `beam2s` | `ex, ey, ep, ed, eq, nep` | 3 | 2 | Standard |
| `beam2ws` | `ex, ey, ep, ed, eq, nep` | 3 | 2 | Standard |
| `beam2ts` | `ex, ey, ep, ed, eq, nep` | 3 | 3 | Standard, `edi` includes the rotation |
| `beam2gs` | `ex, ey, ep, ed, QX, eq, nep` | 3 | 2 | `(es, QX)` or `(es, QX, edi, eci)`. `QX` is a number |
| `beam2gxs` | `ex, ey, ep, ed, QX, eq, nep` | 3 | 2 | Same as `beam2gs` |
| `beam2ds` | `ex, ey, ep, ed, ev, ea` | 6 | | `es`, one row for each row in `ed` |
| `beam3s` | `ex, ey, ez, eo, ep, ed, eq, nep` | 6 | 4 | Standard |

Except for `spring1s` and `beam2ds`, `ed` can have shape (n,), (1, n) or (n, 1),
for one element at a time.

## Flow and stress functions

`ng` is the number of Gauss points. Stress rows have 3 columns with a 3x3 `D`
and 4 columns with a 4x4 `D`.

| Function | Arguments | Returns | One element | Several elements in one call |
| --- | --- | --- | --- | --- |
| `flw2ts` | `ex, ey, D, ed` (**no `ep`**) | `(es, et)` | (1, 2) | (nel, 2). Done |
| `flw2qs` | `ex, ey, ep, D, ed, eq` | `(es, et)` | (1, 2) | `ValueError` |
| `flw2i4s` | `ex, ey, ep, D, ed` | `(es, et, eci)` | (ng, 2) | Fails. Several rows in `ed` are several solutions for the same element: (ng*rows, 2) |
| `flw2i8s` | `ex, ey, ep, D, ed` | `(es, et, eci)` | (ng, 2) | Same as `flw2i4s` |
| `flw3i8s` | `ex, ey, ez, ep, D, ed` | `(es, et, eci)` | (ng, 3) | Same as `flw2i4s` |
| `plants` | `ex, ey, ep, D, ed` | `(es, et)` | (1, 3) | (nel, 3). Done |
| `planqs` | `ex, ey, ep, D, ed, eq` | `(es, et)` | (1, 3) | `ValueError` |
| `plani4s` | `ex, ey, ep, D, ed` | `(es, et, eci)` | (ng, 3) | Fails |
| `soli8s` | `ex, ey, ez, ep, D, ed` | `(es, et, eci)` | (ng, 6) | `ValueError` |
| `plantf` | `ex, ey, ep, es` | `fe`, (6, 1) | | `ValueError` |

`platre` has no matching stress function.

### One or several elements

Decided for `plants` and `flw2ts`, and implemented. The shape of `ex` decides:

| `ex` | Meaning | `ey` | `ed` | Result |
| --- | --- | --- | --- | --- |
| (n,) or (1, n) | One element | n values | One value per dof | (1, ncol) |
| (nel, n) | Several elements | (nel, n) | (nel, ndof) | (nel, ncol) |

Any other combination raises a `ValueError` that names the shapes. The result
always has one row per element, so one element is not a special case. The check is
in the helper `_element_rows` in `core.py`.

Functions with Gauss points take one element per call. With several elements the
result would need a third dimension, or stacked rows that do not show which
element they belong to.

Before this change `plants` accepted one element with several rows in `ed`, but
returned zeros for all rows except the first.

## Invalid input

These raise a `ValueError` that names the argument:

| Input | Functions |
| --- | --- |
| Wrong `ptype` | `plante`, `plantf`, `planqe`, `plani4e`, `hooke` |
| Wrong `ir` | All functions with Gauss points |
| More than one load value | All functions with a one-value load |
| Wrong number of values in `ep`, coordinates, `ed` or `eq` | All functions. Exception: those with one value in `ep` use the first one |
| Wrong size of `D` | All functions with `D` |
| Both nodes in the same place | Bars and beams |
| `eo` parallel to the element | `beam3e`, `beam3s` |

The messages are listed in [error_messages.md](error_messages.md) and tested in
`tests/test_messages.py`. The input is read with the helpers `_values`, `_rows` and
`_matrix` in `core.py`:

``` Python
E, A, I = _values(ep, "ep", "E, A, I")
x1, x2 = _values(ex, "ex", "x1, x2")
D = _matrix(D, "D", 3, 4, 6)
```

## Convention

Implemented for all element functions. The table below lists the decisions, and
the questions that are still open.

1. Argument order: coordinates, `eo`, `ep`, `D`, `ed`, `QX`, `eq`, `nep`. This is
   what almost all functions use today.
2. All input may be lists or arrays. One-value properties and loads may also be
   plain numbers.
3. All matrices are `ndarray`.
4. `Ke` is (n, n) and `fe` is (n, 1), also from `plantf`. `fe` is returned only when `eq` is given.
5. Stress and flow functions return `es, et` in that order, with one row for each
   evaluation point: (1, 3) for `planqs`, (1, 2) for `flw2qs`, (ng, 3) for `plani4s`. Functions with
   Gauss points also return `eci`.
6. `plants` and `flw2ts` handle one or several elements, decided by the shape of
   `ex`. All other functions handle one element per call. Examples and course
   material show the element loop.
7. Invalid input raises `ValueError` with a message that names the argument.
8. N, dNr, JT, dNx and B are written out in each isoparametric element, even when
   that repeats code. Only the Gauss points (`gauss_points`) and the reduction of
   `D` to 3x3 (`_plane_D`) are shared. The same shape functions are public in
   `shape2i4`, `shape2i8` and `shape3i8`, for elements that students write.

## Decisions

| Question | Suggestion | Effect on existing scripts |
| --- | --- | --- |
| Should `fe` be returned only when `eq` is given? | **Done** | `Ke, fe = plani4e(...)` without `eq` must change |
| Swap `soli8s` to `(es, et, eci)`? | **Done** | **Old scripts run but mix up stress and strain.** Needs a clear note in the migration guide |
| Should `es` for one element have one row in `planqs` and `flw2qs`? | **Done**, (1, 3) and (1, 2) | `es[0]` must become `es[0, 0]` |
| Should `plani4s` return `eci`? | **Done** | `es, et = plani4s(...)` must change |
| Keep several rows in `ed` for one element in the `flw*i*s` functions? | Decide after checking course material | Only scripts that pass several solutions, such as time steps |
| Add an unused `ep` to `flw2ts`? | No, keep it as in MATLAB CALFEM | None |
| Rename `eqp` to `eq` in `soli8e`? | **Done** | Only calls that use `eqp=` |
| Should `QX` from `bar2gs` be a number, as from `beam2gs`? | Open. It is an array (1,) | `QX[0]` must become `QX` |
| Return named tuples? | Decide last; the shapes matter more | None, unpacking still works |
