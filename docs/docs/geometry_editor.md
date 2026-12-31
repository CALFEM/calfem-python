# Geometry Editor

To change a geometry in a notebook, use the editor in
[Parameter Studies](parameter_studies.md#change-the-geometry) instead. It works in Colab and in the browser, but
can not draw a geometry from the beginning.

The geometry editor is a window where geometry in 2D is drawn with the mouse. It has straight
lines, holes, regions and markers. It needs Qt:

```bash
pip install "calfem-python[qt]"
```

It opens a window on your computer and can not be used in a notebook that runs on a server, such
as Colab.

![The geometry editor](images/geometry_editor.png)

## Start the editor

The script waits until the window is closed:

```python
import calfem.editor as cfe

g, marker_dict = cfe.edit_geometry()
```

To change a geometry that you have, pass it to the function: `cfe.edit_geometry(g)`. The original
is not changed.

1. Draw in **Surface Mode**. Click the corners of a polygon, and close it with the right mouse
   button. A rectangle is drawn with two clicks.
2. Set markers on lines and points in **Border Mode**. A marker can be a number or a text.
3. Look at the result in **Show Geometry** and **Show Mesh**.

A small or large geometry is drawn in another scale, which is written below the drawing. The
coordinates of the mouse are always those of the geometry, but the grid spacing and the element
size are lengths in the drawing.

## Markers

Lines and points get new numbers in the geometry. `marker_dict` gives the number for each marker
in the window:

```python
bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, marker_dict["left"], 0.0)
```

Regions that were in the geometry from the start keep their markers. New regions are numbered
from 0, without the numbers that are used.

## Continue in a script

**Save Python Script** under Show Geometry writes the geometry as code, which you can read and
change. `to_script` does the same for any geometry, and does not need Qt:

```python
print(g.to_script())
```

```python
g = cfg.Geometry()

g.point([0.0, 0.0])
g.point([0.2, 0.0])
g.point([0.2, 0.1])
g.point([0.0, 0.1])

g.line([0, 1])
g.line([1, 2], marker=1)
g.line([2, 3])
g.line([3, 0], marker=2)

g.surface([0, 1, 2, 3])
```

## What the editor can not do

- Circles, ellipses and splines with more than two points give a `ValueError`, and so does
  geometry in 3D.
- `el_size`, `el_on_curve` and structured surfaces are not kept. The editor gives a warning.

`examples/exe_stress_2d_editor.py` is a complete example.
