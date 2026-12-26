# Element functions today (track 0.3)

Arguments and return values of the 50 element functions in `calfem.core`, as a
basis for choosing one convention for 4.0. The shapes were measured by calling
each function in version 4.0.0.dev0, not taken from the docstrings. Functions
that follow the new convention are marked "Done".

This is a working document for developers and is not part of the published
documentation.

## Main findings

1. **Three functions return `MatrixCompat`, not an array:** `flw2te`, `plani4e`
   and `platre`. For these, `*` is the matrix product. For all others it
   multiplies element by element. `hooke` also returns
   `MatrixCompat`.
2. **`plani4e` always returns `(Ke, fe)`,** also without `eq`. All other
   functions with an optional load return only `Ke` when `eq` is left out.
3. **`plante` returns `fe` as a row (1, 6).** All other `fe` are columns.
   `platre` also returns a row, (1, 12), if `eq` is a plain number.
4. **`soli8s` returns strain before stress,** `(et, es, eci)`. All other
   functions return stress first, as MATLAB CALFEM does. Code that assumes the
   common order runs without an error and mixes up stress and strain.
5. **Stresses in one element have three different shapes:** `(3,)` from
   `planqs`, `(1, 3)` from `plants` and `(n_gauss, 3)` from `plani4s`.
6. **Some functions reject lists,** although their docstrings allow them:
   `flw2qs`, `platre`, `beam3e`, `beam3s`, `spring1s` and `beam2ds`.
7. **Some errors return `None` or print a message** instead of raising an
   exception. The student then gets a confusing error further down.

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
| `beam2de` | `ex, ey, ep` | `[E, A, I, m]` or `[E, A, I, m, a, b]` | none | 6 | `(Ke, Me)`, or `(Ke, Me, Ce)` with `a, b`. Prints its input |
| `beam3e` | `ex, ey, ez, eo, ep, eq` | `[E, G, A, Iy, Iz, Kv]` | 4 values | 12 | Standard. `eo` must be an array |
| `flw2te` | `ex, ey, ep, D, eq` | `[t]` | `q` or `[q]` | 3 | **`MatrixCompat`** |
| `flw2qe` | `ex, ey, ep, D, eq` | `[t]` | `q` or `[q]` | 4 | Standard |
| `flw2i4e` | `ex, ey, ep, D, eq` | `[t, ir]` | `q` or `[q]` | 4 | Standard |
| `flw2i8e` | `ex, ey, ep, D, eq` | `[t, ir]` | `q` or `[q]` | 8 | Standard |
| `flw3i8e` | `ex, ey, ez, ep, D, eq` | `[ir]` | `q` or `[q]` | 8 | Standard |
| `plante` | `ex, ey, ep, D, eq` | `[ptype, t]` | `[bx, by]` | 6 | **`fe` is (1, 6)** |
| `planqe` | `ex, ey, ep, D, eq` | `[ptype, t]` | `[bx, by]` | 8 | Standard |
| `plani4e` | `ex, ey, ep, D, eq` | `[ptype, t, ir]` | `[bx, by]` | 8 | **Always `(Ke, fe)`, `MatrixCompat`** |
| `platre` | `ex, ey, ep, D, eq` | `[t]` | `qz` or array | 12 | **`MatrixCompat`; `fe` is (12, 1) for an array, (1, 12) for a number.** A list for `ex`, `ey` or `eq` fails |
| `soli8e` | `ex, ey, ez, ep, D, eqp` | `[ir]` | `[bx, by, bz]` | 24 | Standard. The load is named **`eqp`** |

For bars and beams, a load with one value must be a list or array: `eq=5.0`
gives a `TypeError`. For heat flow, both `5.0` and `[5.0]` work.

## Section force functions

These return `es` alone, or `(es, edi, eci)` when `nep` is given. `es` has one
row for each evaluation point, two rows by default. `eci` is (nep, 1).

| Function | Arguments | Columns in es | Columns in edi | Returns |
| --- | --- | --- | --- | --- |
| `spring1s` | `ep, ed` | | | A number. `ep=[k]` fails, although documented; `ep=k` works |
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
| `beam2ds` | `ex, ey, ep, ed, ev, ea` | 6 | | `es`, one row for each row in `ed`. **`ed` must have two dimensions** |
| `beam3s` | `ex, ey, ez, eo, ep, ed, eq, nep` | 6 | 4 | Standard. `eo` must be an array |

Except for `spring1s` and `beam2ds`, `ed` can have shape (n,), (1, n) or (n, 1),
for one element at a time.

## Flow and stress functions

`ng` is the number of Gauss points. Stress rows have 3 columns with a 3x3 `D`
and 4 columns with a 4x4 `D`.

| Function | Arguments | Returns | One element | Several elements in one call |
| --- | --- | --- | --- | --- |
| `flw2ts` | `ex, ey, D, ed` (**no `ep`**) | `(es, et)` | (1, 2) | (nel, 2). Done |
| `flw2qs` | `ex, ey, ep, D, ed, eq` | `(es, et)` | (2,) | Fails |
| `flw2i4s` | `ex, ey, ep, D, ed` | `(es, et, eci)` | (ng, 2) | Fails. Several rows in `ed` are several solutions for the same element: (ng*rows, 2) |
| `flw2i8s` | `ex, ey, ep, D, ed` | `(es, et, eci)` | (ng, 2) | Same as `flw2i4s` |
| `flw3i8s` | `ex, ey, ez, ep, D, ed` | `(es, et, eci)` | (ng, 3) | Same as `flw2i4s` |
| `plants` | `ex, ey, ep, D, ed` | `(es, et)` | (1, 3) | (nel, 3). Done |
| `planqs` | `ex, ey, ep, D, ed, eq` | `(es, et)` | (3,) | `ValueError` |
| `plani4s` | `ex, ey, ep, D, ed` | `(es, et)`, **no `eci`** | (ng, 3) | Fails |
| `soli8s` | `ex, ey, ez, ep, D, ed` | **`(et, es, eci)`** | (ng, 6) | `ValueError` |
| `plantf` | `ex, ey, ep, es` | `fe`, **(6,) for plane stress, (6, 1) for plane strain** | | `ValueError` |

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

| Input | Result today |
| --- | --- |
| Wrong `ir` in `flw2i4e`, `flw2i8e`, `flw3i8e` | Returns `None` |
| Wrong `ptype` in `plante`, `plani4e` | Returns `None` |
| Two loads in `beam2ge` | Returns `None` |
| Wrong `ir` in `plani4e`, `soli8e` | `ValueError` |

## Proposed convention

A starting point for discussion. Only point 6 is decided and implemented.

1. Argument order: coordinates, `eo`, `ep`, `D`, `ed`, `QX`, `eq`, `nep`. This is
   what almost all functions use today.
2. All input may be lists or arrays. One-value properties and loads may also be
   plain numbers.
3. All matrices are `ndarray`. `MatrixCompat` is removed from `core`.
4. `Ke` is (n, n) and `fe` is (n, 1), also from `plantf`. `fe` is returned only when `eq` is given.
5. Stress and flow functions return `es, et` in that order, with one row for each
   evaluation point: (1, 3) for `planqs`, (1, 2) for `flw2qs`, (ng, 3) for `plani4s`. Functions with
   Gauss points also return `eci`.
6. `plants` and `flw2ts` handle one or several elements, decided by the shape of
   `ex`. All other functions handle one element per call. Examples and course
   material show the element loop.
7. Invalid input raises `ValueError` with a message that names the argument.

## Decisions needed

| Question | Suggestion | Effect on existing scripts |
| --- | --- | --- |
| Should `fe` be returned only when `eq` is given? | Yes, as almost all functions do now | `Ke, fe = plani4e(...)` without `eq` must change |
| Swap `soli8s` to `(es, et, eci)`? | Yes | **Old scripts run but mix up stress and strain.** Needs a clear note in the migration guide |
| Should `es` for one element have one row, (1, 3)? | Yes | `es[0]` from `planqs` must become `es[0, 0]` |
| Should `plani4s` return `eci`? | Yes | `es, et = plani4s(...)` must change |
| Keep several rows in `ed` for one element in the `flw*i*s` functions? | Decide after checking course material | Only scripts that pass several solutions, such as time steps |
| Add an unused `ep` to `flw2ts`? | No, keep it as in MATLAB CALFEM | None |
| Rename `eqp` to `eq` in `soli8e`? | Yes | Only calls that use `eqp=` |
| Return named tuples? | Decide last; the shapes matter more | None, unpacking still works |
