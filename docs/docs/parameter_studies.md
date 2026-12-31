# Parameter Studies

What happens to the bending moment if the beam is made stiffer? In a notebook you can move a slider and
see the answer at once. You need two functions: one that calculates, and one that draws.

The sliders come from the package ipywidgets, which is installed with
`pip install "calfem-python[notebook]"`.

## A function that calculates

This is an ordinary calculation of a frame with three beam elements. It is placed in a function, where the
arguments are the values that you want to change: a horizontal force `H` and the moment of inertia `I` of
the horizontal beam.

``` Python
import numpy as np
import calfem.core as cfc
import calfem.utils as cfu
import calfem.vis_mpl as cfv

edof = np.array([[4, 5, 6, 1, 2, 3], [7, 8, 9, 10, 11, 12], [4, 5, 6, 7, 8, 9]])
ex = np.array([[0, 0], [6, 6], [0, 6]])
ey = np.array([[4, 0], [4, 0], [4, 4]])
eq = np.array([[0, 0], [0, 0], [0, -10e3]])
bc = np.array([1, 2, 3, 10, 11])


def frame(H, I):
    E = 200e9
    ep = np.array([[E, 2e-3, 1.6e-5], [E, 2e-3, 1.6e-5], [E, 6e-3, I]])

    K = np.zeros((12, 12))
    f = np.zeros((12, 1))
    f[3] = H

    for i in range(3):
        Ke, fe = cfc.beam2e(ex[i], ey[i], ep[i], eq[i])
        K, f = cfc.assem(edof[i], K, Ke, f, fe)

    a, r = cfc.solveq(K, f, bc)

    ed = cfc.extract_ed(edof, a)
    es = [cfc.beam2s(ex[i], ey[i], ep[i], ed[i], eq[i], nep=21)[0] for i in range(3)]
    return a, r, es
```

`K` and `f` are created inside the function, so each calculation starts from zero.

## Sliders

The second function draws the result. `interact` makes one slider for each argument, and calls the function
each time a slider is moved:

``` Python
from ipywidgets import interact


def draw_frame(H=2, I=54):
    a, r, es = frame(1e3*H, 1e-6*I)

    cfv.figure()
    for i in range(3):
        cfv.secforce2(ex[i], ey[i], es[i][:, 2], [2, 1], 2e-5)
    cfv.axis([-1.5, 7.5, -0.5, 5.5])
    cfv.title("Largest moment %.1f kNm" % (abs(np.vstack(es)[:, 2]).max()/1e3))
    cfv.show_and_wait()


interact(draw_frame, H=(0, 20), I=(10, 200));
```

![Two sliders, and the moment diagram below them](images/parameter_study.png)

- `H=(0, 20)` gives the smallest and largest value. A third number is the step, as in `(0, 20, 5)`.
- The values after `=` in `def draw_frame(H=2, I=54)` are where the sliders start.
- With whole numbers the slider gives whole numbers. That is why `H` is in kN and `I` in
  10<sup>-6</sup> m<sup>4</sup> here, and are changed to N and m<sup>4</sup> in the call to `frame`.

## A table

The same function in a loop gives a table for a report. This also works in a script.

``` Python
values = np.array([10, 25, 50, 100, 200])*1e-6
moments = [abs(np.vstack(frame(2e3, I)[2])[:, 2]).max() for I in values]

cfu.disp_array(np.column_stack((values, moments)), ["I (m4)", "Largest moment (Nm)"])
```

## Change the geometry

`GeometryEditor` is used in the same way as a slider, but the value is a geometry. Drag the blue points in
the drawing, and the function is called with the changed geometry. Here each line is a bar in a truss:

``` Python
import calfem.geometry as cfg
import calfem.widgets as cfw

truss = cfg.Geometry()

truss.point([0, 0])         # 0, support
truss.point([2, 0])
truss.point([4, 0])         # 2, here is the load
truss.point([0, 1.5])       # 3, support
truss.point([2, 1.5])

for bar in [[0, 1], [1, 2], [3, 4], [4, 2], [0, 4], [1, 4]]:
    truss.line(bar)


def draw_truss(g):
    coords = np.array(g.getPointCoords())[:, :2]
    bars = np.array([curve[1] for curve in g.curves.values()])

    # Point 0 has the dofs 1 and 2, point 1 the dofs 3 and 4 ...

    edof = np.array([[2*p + 1, 2*p + 2, 2*q + 1, 2*q + 2] for p, q in bars])
    ep = [200e9, 5e-4]

    K = np.zeros((10, 10))
    f = np.zeros((10, 1))
    f[5] = -10e3

    for eltopo, (p, q) in zip(edof, bars):
        Ke = cfc.bar2e(coords[[p, q], 0], coords[[p, q], 1], ep)
        K = cfc.assem(eltopo, K, Ke)

    a, r = cfc.solveq(K, f, np.array([1, 2, 7, 8]))

    cfv.figure(fig_size=(7, 3.5))
    for eltopo, (p, q) in zip(edof, bars):
        ex, ey = coords[[p, q], 0], coords[[p, q], 1]
        N = cfc.bar2s(ex, ey, ep, cfc.extract_ed(eltopo, a))[0, 0]
        cfv.plt.plot(ex, ey, color="tab:red" if N < 0 else "tab:blue", linewidth=1 + abs(N)/5e3)
        cfv.plt.text(ex.mean(), ey.mean(), "%.1f" % (N/1e3), ha="center", bbox=dict(fc="white", ec="none", pad=1))
    cfv.plt.axis("equal")
    cfv.title("Normal forces (kN). Red is compression")
    cfv.show_and_wait()


interact(draw_truss, g=cfw.GeometryEditor(truss, move={1: "xy", 2: "xy", 4: "xy"}));
```

`move` has the points that can be moved, and the directions. The supports, point 0 and 3, stay in place. Without
`move` all points can be moved, and points can be added and removed:

| | |
| --- | --- |
| Drag a point | It follows the grid. Hold Alt to move it freely |
| Click a point | Type its coordinates, or remove it |
| Double-click a line | Adds a point, so that the line becomes two |
| Click a line | Type its marker |

If a point on a circle is moved, the radius changes. The drawing turns red if two sides of a surface cross, and
then the function is not called.

Give the editor a name to use the changed geometry in the next cell, or to write it as code:

```python
editor = cfw.GeometryEditor(truss)
interact(draw_truss, g=editor);
```

```python
print(editor.value.to_script())
```

A geometry with surfaces can be meshed with `calfem.mesh` in the function, as in `examples/exm_bracket.ipynb`.
Ellipses, B-splines and 3D can not be edited.

## Advice

- **End with `cfv.show_and_wait()`.** Without it, `calfem.vis_plotly` shows nothing when the slider is
  moved.
- **Use the same scale for all values.** Otherwise the drawing is adjusted to each result, and two values
  can not be compared. Give a number for the scale factor in `secforce2` and `eldisp2`, limits in
  `cfv.axis`, and `clim` for colors.
- **Place tables and printed text after the figure.** Text above the figure makes the page jump when the
  slider is moved.
- **Wait until the mouse is released if the calculation is slow.** A few hundred elements can follow the
  slider. For larger meshes, write the slider like this:

``` Python
from ipywidgets import IntSlider

interact(draw_frame, H=IntSlider(2, min=0, max=20, continuous_update=False), I=(10, 200));
```

## Examples

- `examples/exs_beam2_study.ipynb` is the frame on this page.
- `examples/exm_plate_study.ipynb` is a plate with a hole. The slider changes the radius, and each value
  gets a new mesh. The hole can also be changed with the mouse.
- `examples/exs_truss_shape.ipynb` is the truss on this page.
- `examples/exm_bracket.ipynb` is a bracket, where the shape can be changed to lower the stresses.

## If the notebook stops

Versions 7.0 to 7.3 of ipykernel, the part of Jupyter that runs Python, have an error that sometimes
makes the notebook stop when a slider is moved. No more cells are run until you choose
**Kernel > Restart**. It is corrected in version 7.4, for Python 3.11 and later:

    pip install "ipykernel>=7.4"

With Python 3.10, use an older version: `pip install "ipykernel<7"`.
