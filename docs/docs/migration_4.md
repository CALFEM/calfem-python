# Migrating from 3.x to 4.0

CALFEM for Python 4.0 removes modules that duplicated other parts of the
library. This page lists what was removed and what to use instead. Scripts that
only use `calfem.core`, `calfem.geometry`, `calfem.mesh`, `calfem.utils` and
`calfem.vis_mpl` are not affected by the changes listed here.

To keep running an old script unchanged, install the 3.6 version:

```bash
pip install "calfem-python<4"
```

## Removed modules

| Removed | Use instead |
| --- | --- |
| `calfem.core_compat` | `calfem.core` |
| `calfem.vis_visvis` | `calfem.vis` (Matplotlib) or `calfem.vis_plotly` |
| `calfem.solver` | An explicit element loop, see below |

The `visvis` extra (`pip install calfem-python[visvis]`) is also removed.

## From core_compat to core

### Matrices are NumPy arrays

Functions in `core_compat` returned a matrix type where `*` was the matrix
product. `calfem.core` returns NumPy arrays, where `*` multiplies element by
element. **Old expressions may run without an error and give wrong results.**

| `core_compat` | `core` |
| --- | --- |
| `A*B` | `A @ B` |
| `A.T*B*A` | `A.T @ B @ A` |
| `A.I` | `np.linalg.inv(A)` |

### Renamed functions

| `core_compat` | `core` |
| --- | --- |
| `bar2g` | `bar2ge` |
| `beam2d` | `beam2de` |
| `beam2g` | `beam2gxe` |
| `beam2t` | `beam2te` |
| `beam2w` | `beam2we` |

`beam2gxe` uses the same exact solution as the old `beam2g`. The similarly named
`beam2ge` uses a linearised geometric stiffness and gives different values.

### Changed arguments

| Function | Change |
| --- | --- |
| `bar1e` | `bar1e(ep)` is now `bar1e(ex, ep, eq=None)` |
| `bar1s` | `bar1s(ep, ed)` is now `bar1s(ex, ep, ed, eq=None, nep=None)` |
| `beam2gs` | Argument `N` is now named `QX` |
| `beam3s` | Argument `n` is now named `nep` |

For a spring with stiffness `k`, use `spring1e(k)` and `spring1s(k, ed)`.

## From vis_visvis to vis

`calfem.vis` has the drawing functions of `vis_visvis` under the same names. The
functions `visApp`, `showAndWaitNative` and `waitDisplayNative` have no
replacement; use `show_and_wait`.

To show a figure in a Qt window, use `figure_widget`:

```python
fig = cfv.figure()
layout.addWidget(cfv.figure_widget(fig))
```

`calfem.ui.app_instance` no longer takes the argument `useVisVis`. It returns the
running `QApplication`, or creates one, like `init_qt_app`.

## From solver to an element loop

`Plan2DSolver` and `Flow2DSolver` hid the assembly. Write the steps out:

```python
K = lil_matrix((n_dofs, n_dofs))
f = np.zeros((n_dofs, 1))

for eltopo, elx, ely in zip(mesh.edof, mesh.ex, mesh.ey):
    Ke = cfc.planqe(elx, ely, ep, D)
    cfc.assem(eltopo, K, Ke)

bc, bc_val = cfu.apply_bc(mesh.bdofs, bc, bc_val, left_id, 0.0)
cfu.apply_force_total(mesh.bdofs, f, top_id, -10e5, dimension=2)

a, r = cfc.spsolveq(K, f, bc, bc_val)
ed = cfc.extract_eldisp(mesh.edof, a)
```

`examples/exm_qt_app.py` shows the complete program, including the element
stresses.
