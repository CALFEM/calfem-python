# Edit the geometry in a notebook (track 3.6)

Proposal, December 2026. There is a working prototype in [geometry_widget](geometry_widget/). Nothing has been added to
the library.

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
interact(draw_truss, g=GeometryEditor(truss))     # a geometry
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

## What was tested

With a real mouse in Chrome:

| | JupyterLab 4.7 | JupyterLite 0.9 |
| --- | --- | --- |
| Truss | Figure after 0.1 seconds | 0.2 seconds |
| Bracket, meshed with Gmsh | 0.2 seconds | Gmsh does not exist there |
| Quarter of a plate with a hole | | The arc keeps its shape |

Adding and removing points, typed coordinates, undo, and lines that cross were tested in JupyterLab. **VS Code, Colab, Firefox and tablets have not been
tried.** The package that is used, `anywidget`, lists VS Code and Colab as supported.

To try it, open `docs/design/geometry_widget/try_it.ipynb`. Its first cell installs `anywidget`.

## Cost

The prototype is about 100 lines of Python and 300 lines of JavaScript, in one file each, without build tools. The Qt editor is 7900 lines, of
which 5500 are generated.

It needs `anywidget`, a small package in Python that lets a widget be written as one JavaScript file. Without it we would have to
build and publish a JavaScript package. In JupyterLite it must be installed when the site is built.

Someone must maintain the JavaScript. The mathematics of splines and arcs is also in it, since the curves are drawn while the
mouse moves.

## Decisions

1. **Add it to the library?** Suggestion: yes, as `GeometryEditor` in a new module `calfem.widgets`, imported as `cfw`.
2. **What can it do?** Suggestion: what the table above says. It does not draw meshes or results, and starts from a geometry in
   the notebook. Drawing a new geometry from an empty window is not included.
3. **How is it used?** Suggestion: with `interact`, as a slider. The result is updated when the mouse is released, and
   with `continuous_update=True` while it moves.
4. **`anywidget`?** Suggestion: in the group `notebook`.
5. **Curves?** Suggestion: lines, splines and circles. `ValueError` for ellipses, B-splines and 3D.
6. **The Qt editor?** Suggestion: unchanged in 4.0. It can still draw from an empty window. Decide after a course has used the new
   one if it should be removed.
7. **Notebooks?** Suggestion: a truss for the exercises in the browser, and the plate with a hole in `exm_plate_study.ipynb`, where
   the slider for the radius is compared with dragging the hole.
8. **Tests?** Suggestion: the Python part in the ordinary tests, and the mouse in Chrome in the workflow that publishes the
   exercises.
9. **`maint/3.6`?** Suggestion: nothing.

## Work

1. The module, with checks of the arguments, documentation and tests.
2. The two notebooks, and `anywidget` when the site with exercises is built.
3. A section in the page about parameter studies, and in the page about the Qt editor.

To be tried by hand: VS Code, and Colab by someone with a Google account.

Not included: 3D, drawing from an empty window, and changing loads or supports in the drawing.
