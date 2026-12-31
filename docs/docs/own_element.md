# Writing your own element

An isoparametric element is a loop over Gauss points. CALFEM has the points and the
shape functions, and you write the rest:

| Function | Returns |
| --- | --- |
| `gauss_points(ir, dim)` | Coordinates and weight of each Gauss point |
| `shape2i4(xsi, eta)` | Shape functions of a 4 node element, and their derivatives |
| `shape2i8(xsi, eta)` | The same for an 8 node element |
| `shape3i8(xsi, eta, zet)` | The same for an 8 node solid element |

## A heat flow element with a capacity matrix

`flw2i4e` returns the conductivity matrix `Ke` and the load vector `fe`. When the
temperature changes with time, a capacity matrix `Ce` is also needed. This element
returns all three:

```python
import numpy as np
import calfem.core as cfc

def flow_element(ex, ey, ep, D, c, q):
    t, ir = ep
    coords = np.array([ex, ey]).T

    Ke = np.zeros((4, 4))
    Ce = np.zeros((4, 4))
    fe = np.zeros((4, 1))

    for xsi, eta, w in cfc.gauss_points(ir, dim=2):
        N, dNr = cfc.shape2i4(xsi, eta)

        # Derivatives with respect to x and y
        JT = dNr @ coords
        detJ = np.linalg.det(JT)
        B = np.linalg.inv(JT) @ dNr

        Ke += B.T @ D @ B * t*detJ*w
        Ce += N.T @ N * c * t*detJ*w
        fe += N.T * q * t*detJ*w

    return Ke, Ce, fe
```

`t` is the thickness, `ir` the number of Gauss points in each direction, `c` the heat
capacity per unit volume and `q` the heat supply per unit volume. `dNr` contains the
derivatives with respect to `xsi` and `eta`.

## Checking the element

Test a new element alone before using it in a model. First compare with something
known. Here `Ke` and `fe` must be the same as from `flw2i4e`:

```python
ex = [0, 2, 3, 0]
ey = [0, 0, 2, 2]
D = 4*np.eye(2)

Ke, Ce, fe = flow_element(ex, ey, [0.5, 2], D, 10, 3)
Ke_ref, fe_ref = cfc.flw2i4e(ex, ey, [0.5, 2], D, 3)

print(np.allclose(Ke, Ke_ref), np.allclose(fe, fe_ref))
```

Then use what must be true. If all nodes have the same temperature there is no heat
flow, so each row in `Ke` must add up to zero. The terms in `Ce` must add up to the heat
capacity of the element, `c*t*A = 10*0.5*5 = 25`:

```python
print(np.allclose(Ke.sum(axis=1), 0))
print(np.isclose(Ce.sum(), 25))
```

All four checks print `True`.

`check_element` does the same kind of checks, and some more, for the matrix of a heat
flow or solid element:

```python
import calfem.check as cfck

cfck.check_element(Ke, ex, ey, D, 0.5)
```

It prints one line per check. If something is wrong, it also tells what it found and
where to look:

```text
  WRONG  Known solution
         T = x should give a.T @ Ke @ a = 10, but gives 8.
         Look at B, detJ, the thickness and the weights.
```

The choice of test element is important:

- Use an element without right angles, and a thickness that is not 1. In a square with
  side 2 and thickness 1, `JT` is the unit matrix and `detJ` and `t` are 1, so you will
  not see if they are missing.
- Test with both `ir = 2` and `ir = 3`. With `ir = 2` all weights are 1, so you will not
  see if `w` is missing.

`check_element` only looks at `Ke`. Check `fe` and `Ce` with sums as above.

If the nodes are numbered clockwise, `detJ` is negative, and so are the terms on the
diagonal of `Ke`. The element functions in CALFEM stop with an error in that case.

## Template

The script `examples/exs_own_element.py` contains a 4 node heat flow element where the
most important lines are left for you to write. Run it as you go, and the checker tells
what remains.
