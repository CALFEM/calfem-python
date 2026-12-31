# Edit the geometry in a notebook (track 3.6)

Agreed and implemented, December 2026: `GeometryEditor` in `src/calfem/widgets.py` and `geometry_editor.js`. It is described in
[Parameter Studies](../docs/parameter_studies.md#change-the-geometry).

This is a working document for developers and is not part of the published
documentation.

## Purpose

Examples and notebooks should be more interactive. The student changes the geometry with the mouse, and sees at once
what happens to the forces or the stresses. This was the original idea with the
[geometry editor](geometry_editor.md), but it is a Qt window that needs an installation and can not be used in Colab
or JupyterLite.

The new editor does one thing: it changes a geometry that already exists in the notebook. Meshes and
results are drawn by the functions we have, `calfem.vis_mpl` and `calfem.vis_plotly`.

## How it is used

The geometry is used as a slider. The student already knows this from [parameter studies](../docs/parameter_studies.md):

``` Python
interact(draw_plate, R=(10, 60))                  # a number
interact(draw_truss, g=cfw.GeometryEditor(truss)) # a geometry
```

`draw_truss(g)` is an ordinary function, with `K`, `f`, `a`, `r` and the element loop written out. It gets a `Geometry`
and is called each time the geometry has been changed.

![A truss that is changed with the mouse](images/geometry_widget.png)

| | |
| --- | --- |
| Drag a point | It follows a grid. Hold Alt to move it freely |
| Click a point | Type its coordinates, or remove it |
| Double-click a line | Adds a point, so that the line becomes two |
| Click a line | Type its marker |
| Undo, Reset | |

`move={1: "x", 3: "xy"}` decides which points can be moved, and in which directions. Then no points can be added or removed.
An exercise can use this to keep the supports in place, or to let a point on a hole only change the radius. If a point on an arc
is moved, the other points on the arc follow, so that it is still a circle.

If two sides of a surface cross, the drawing turns red and the result is not updated, since Gmsh can not mesh it.

`editor.value` is the changed geometry, and `editor.value.to_script()` writes it as code.

## What was tested with the prototype

With a real mouse in Chrome:

| | JupyterLab 4.7 | JupyterLite 0.9 |
| --- | --- | --- |
| Truss | Figure after 0.1 seconds | 0.2 seconds |
| Bracket, meshed with Gmsh | 0.2 seconds | Gmsh does not exist there |
| Quarter of a plate with a hole | | The arc keeps its shape |

Adding and removing points, typed coordinates, undo, and lines that cross were tested in JupyterLab. **VS Code, Colab, Firefox and tablets have not been
tried.** The package that is used, `anywidget`, lists VS Code and Colab as supported.

## Cost

It is about 100 lines of Python and 300 lines of JavaScript, in one file each, without build tools. The Qt editor is 7900 lines, of
which 5500 are generated.

It needs `anywidget`, a small package in Python that lets a widget be written as one JavaScript file. Without it we would have to
build and publish a JavaScript package. In JupyterLite it must be installed when the site is built.

Someone must maintain the JavaScript. The mathematics of splines and arcs is also in it, since the curves are drawn while the
mouse moves.

## Decisions

1. **Add it to the library?** Yes, as `GeometryEditor` in a new module `calfem.widgets`, imported as `cfw`.
2. **What can it do?** What the table above says. It does not draw meshes or results, and starts from a geometry in
   the notebook. Drawing a new geometry from an empty window is not included.
3. **How is it used?** With `interact`, as a slider. The result is updated when the mouse is released, and
   with `continuous_update=True` while it moves.
4. **`anywidget`?** In the group `notebook`.
5. **Curves?** Lines, splines and circles. `ValueError` for ellipses, B-splines and 3D.
6. **The Qt editor?** Unchanged in 4.0. It can still draw from an empty window. Decide after a course has used the new
   one if it should be removed.
7. **Notebooks?** A truss for the exercises in the browser, and the plate with a hole in `exm_plate_study.ipynb`, where
   the slider for the radius is compared with dragging the hole.
8. **Tests?** The Python part in the ordinary tests, and the mouse in Chrome in the workflow that publishes the
   exercises.
9. **`maint/3.6`?** Nothing.

## Tests

- `tests/test_widgets.py`: what happens in Python when the drawing sends a change.
- `docs/exercises/run_in_browser.py`: moves a point with the mouse in Chrome in each notebook that has an editor, on GitHub before the
  exercises are published.
- The notebooks are `exs_truss_shape.ipynb` for the browser, and `exm_bracket.ipynb` and `exm_plate_study.ipynb` with Gmsh. The bracket
  was not in the proposal, but came from the prototype.

To be tried by hand: VS Code, and Colab by someone with a Google account.

Not included: 3D, drawing from an empty window, and changing loads or supports in the drawing.
