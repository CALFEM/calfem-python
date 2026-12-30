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
  gets a new mesh.

## If the notebook stops

Versions 7.0 to 7.3 of ipykernel, the part of Jupyter that runs Python, have an error that sometimes
makes the notebook stop when a slider is moved. No more cells are run until you choose
**Kernel > Restart**. It is corrected in version 7.4, for Python 3.11 and later:

    pip install "ipykernel>=7.4"

With Python 3.10, use an older version: `pip install "ipykernel<7"`.
