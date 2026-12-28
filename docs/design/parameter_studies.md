# Parameter studies in notebooks (track 3.3)

Agreed and implemented December 2026. All suggestions below were followed. The published page is
`docs/docs/parameter_studies.md`.

This is a working document for developers and is not part of the published
documentation.

## Purpose

A student changes a load, a stiffness or a dimension and sees what happens to the displacements and
section forces. The calculation must still be the student's own, with `K`, `f`, `a`, `r` and the element
loop in sight.

## Prototype

The calculation from `exs_beam2.py` is put in a function:

```python
def frame(H, I):
    ep = np.array([[E, A1, I1], [E, A1, I1], [E, A2, I]])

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

The same function is then used in two ways.

**With sliders.** A second function draws the result, and `interact` from the package ipywidgets calls it
when a slider is moved:

```python
from ipywidgets import interact

def draw_frame(H=2, I=54):                       # kN and 10^-6 m4
    a, r, es = frame(1e3*H, 1e-6*I)
    cfv.figure()
    for i in range(3):
        cfv.secforce2(ex[i], ey[i], es[i][:, 2], [2, 1], 2e-5)
    cfv.axis([-1.5, 7.5, -0.5, 5.5])
    cfv.title("Largest moment %.1f kNm" % (abs(np.vstack(es)[:, 2]).max()/1e3))
    cfv.show_and_wait()

interact(draw_frame, H=(0, 20), I=(10, 200));
```

![Two sliders and the moment diagram](images/parameter_study.png)

**With a loop.** This gives a table or a curve for a report, and also works in a script:

```python
I = np.array([10, 25, 50, 100, 200])*1e-6
M = [abs(np.vstack(frame(2e3, value)[2])[:, 2]).max() for value in I]
cfu.disp_array(np.column_stack((I, M)), ["I (m4)", "M (Nm)"])
```

## What was found

Tested in real kernels with IPython 8.0 and ipywidgets 7.7, and with IPython 9.19 and ipywidgets 8.1. The
sliders were also dragged with the mouse in JupyterLab 4.7, in Chrome.

| | Result |
| --- | --- |
| `vis_mpl`, and `disp_array` and other tables | Work, and no figures are left in memory |
| `vis_plotly` with `show_and_wait()` last | Works |
| `vis_plotly` without `show_and_wait()` | **Nothing is shown**. All the figures appear at the next `show()` |
| A new mesh from Gmsh for each value | Works |
| An error in the function, for example a singular matrix | The error is shown below the slider |
| **`cfv.axis([...])` after `secforce2`, `eldraw2` and others, in `vis_mpl`** | **The limits for x are ignored**, with a red message from Matplotlib. The same happens in scripts |
| A figure that is alone, or followed by a table | Stays in place when the slider is dragged |
| A table or message **before** the figure | **The page jumps** at every step |
| A slow calculation, 0.5 s for each value | Shows fewer steps. The last figure came 0.6 s after the mouse was released |

The time for one value, for a plate with quadrilaterals:

| Elements | Element loop, solving and stresses | Figure |
| --- | --- | --- |
| 50 | 0.1 s | 0.1 s |
| 200 | 0.5 s | 0.1 s |
| 800 | 1.7 s | 0.1 s |
| 1800 | 4.1 s | 0.1 s |

Almost all the time is the element loop and the stresses. Sliders suit up to about 200 elements. For
larger meshes the calculation should start when the mouse is released:
`E=FloatSlider(200, min=10, max=300, continuous_update=False)`.

`calfem.intvis` has a window in Qt with one text field for each variable. It was never finished: the
buttons do nothing and the new values can not be read. Only `examples/experimental/exint1.py` uses it.

JupyterLite, Colab and VS Code have not been tested.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. `interact` directly, described in the documentation | No new functions in CALFEM. The student learns something that works in all of Python | An import from another package |
| B. An own function, such as `cfu.study(frame, H=(0, 20))` | Could have units and good defaults | One more thing to learn, and it does the same as `interact` |
| C. Finish `intvis` | Works in scripts | Needs Qt, and does not work in notebooks in the browser |

## Decisions

1. **New functions in CALFEM?** Suggestion: A, no. What is needed is a description, examples and a
   correction.
2. **How is the calculation written?** Suggestion: as above, one function that calculates and returns, and
   one that draws. The same calculation then works with sliders, in a loop and in a script.
3. **`cfv.axis` ignores the limits?** Suggestion: correct it in `vis_mpl`, on `maint/3.6` as well as
   `develop`. The figures in `exs_bar2.py`, `exs_beam2.py`, `exn_beam2g.py` and `exn_beam2g_b.py` then get the limits
   that are written in the script.
4. **ipywidgets?** Suggestion: add `ipywidgets>=7.7` to the group `notebook`, and to the group `test`. CALFEM never
   imports it.
5. **`intvis`?** Suggestion: remove it in 4.0 together with `exint1.py`, and note it in the migration
   guide.
6. **Documentation?** Suggestion: a page "Parameter Studies" with the two functions, the loop, and four
   pieces of advice: end with `cfv.show_and_wait()`, put tables after the figure, use the same `clim`, scale
   factor and axes for all values, and use `continuous_update=False` if it is slow.
7. **Examples?** Suggestion: two short notebooks. `exs_beam2_study.ipynb` is the frame above.
   `exm_plate_study.ipynb` is a plate with a hole, where the radius changes the mesh.
8. **Plotly figures without `show()`?** Suggestion: only the advice in 6. The same rule holds in a script.

## Work

All steps are done.

1. Correct `cfv.axis`, with a test, on `maint/3.6` and `develop`.
2. Remove `intvis` and `exint1.py`, and add ipywidgets to the groups.
3. The page and the two notebooks. The code in the page and the notebooks are run by the tests, and a
   test moves a slider in a real kernel (`tests/test_parameter_studies.py`).

Not included: step-through assembly (3.4), and trying the notebooks in JupyterLite and Colab (3.5).
