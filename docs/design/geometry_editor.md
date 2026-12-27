# The geometry editor (track 2.5)

Decided and implemented in December 2026.

This is a working document for developers and is not part of the published
documentation.

## What existed before

`calfem.editor` is a Qt window where geometry is drawn with the mouse. It was written by
Karl Eriksson (2021) and has had two commits since February 2024: the move to the
current package layout and the change from PyQt5 to PySide6 and qtpy.

| File | Lines | Contents |
| --- | --- | --- |
| `editor.py`, `editor_scene.py` | 2267 | The program |
| `editor_ui.py`, `editor_resources.py` | 5469 | Generated from `editor.ui` and the icons |
| `editor.ui` | | Installed with the package but not used when the program runs |

Qt is optional (`calfem-python[qt]`), and nothing else in CALFEM imports the editor. Besides the
editor, `calfem.ui` and figures in Qt windows use Qt, so the `qt` group is needed anyway.

There were no tests. The documentation mentioned the editor in the list of optional packages, but
did not say how it is used. The only example is `exe_stress_2d_editor.py`.

## What worked

Tested without a screen, with PySide6 6.11 and PyQt6 6.12: drawing a rectangle with the mouse,
the four tabs, making a mesh, and saving geometry and arrays. Straight-sided geometries with
holes and with several regions could be loaded and came back with the same points.

## What did not work

`edit_geometry(g)` opens a geometry from a script and returns the changed one. These were the
results when nothing was changed in the window:

| Geometry | Result |
| --- | --- |
| Circle or ellipse | **The arc becomes a straight line, without a message.** A quarter circle with area 7804 comes back as a triangle with area 5000 |
| Spline with three points | **The program hangs** |
| Region markers | **Replaced with 0, 1, 2 ...** Elements can get the wrong material |
| `el_size`, `el_on_curve`, structured surfaces | Lost without a message |
| Markers on a hole | `TypeError` |
| A square with side 0.1 | "There exists a polygon overlapping itself", and no geometry is returned |
| Side 1 | One pixel in the window. The largest zoom is 8 |
| Lines that cross | Returns one value and not two, so that `g, markers = edit_geometry(g)` gives a `TypeError` |

"Save mesh" saved the geometry and not the mesh. A mesh could not be saved after `create()`, since
it had an open file.

When an edge was split, one half lost its marker, and `marker_dict` had a number that no curve
used. The markers of a deleted polygon were used again for a new polygon in the same place.

Of 60 random polygons, with sizes from about 0.01 to 1000 and with markers, 11 were not returned and
the other 49 had a changed region marker.

The editor gives curves and points new marker numbers. This is intended: `marker_dict` translates
from the text or number in the window to the new number, as the example shows.

The result is a geometry object, or a file that only Python can read (pickle). The student does
not see how the geometry would be written in a script.

## Alternatives

| | For | Against |
| --- | --- | --- |
| A. Keep it and correct the errors | No change for users. A small correction, see below | The code stays in the library |
| B. Its own package, `calfem-editor` | Smaller library. Own releases | Two repositories, releases and test setups to maintain. Users must change the installation. The errors must be corrected anyway |
| C. Remove it | Nothing to maintain | Users lose a program that mostly works. Only right if nobody uses it |
| D. Replace it with a notebook widget | Works in Colab and JupyterLite | A new program to write and maintain, and track 3 has not started |

B solves a problem that is already solved: Qt is optional, and the editor is not loaded unless a
script imports it.

## Decisions

1. The editor stays in `calfem-python`, and its errors are corrected.
2. `ValueError` for curves that are not straight lines and for 3D. A warning about `el_size`,
   `el_on_curve` and structured surfaces. Support for curves is not added.
3. `Geometry.to_script()` writes the geometry as Python code, and the editor has the button "Save
   Python Script". The student draws, and then sees and continues with the code.
4. `edit_geometry` always returns two values, `None, {}` if the window is empty.
5. No other new features in 4.0.
6. `maint/3.6` only gets the `ValueError` for curves, since the wrong geometry and the hang gave no
   message.
7. No notebook widget now. Decide in track 3 if a course asks for it.

## How it works

- **Scale.** The geometry is drawn in a scale that is a power of 10, so that its size is between
  100 and 1000 in the window. The grid then has simple coordinates also in the geometry. The
  editor remembers the coordinates that were loaded, and gives back exactly the same numbers.
- **Crossing lines** are found from their end points, and not from the width they have on the
  screen. The window stays open until the geometry is correct.
- **Region markers** are stored with the polygon. A new region gets the first free number.
- **Split edges.** Both parts keep the marker of the edge.
- **The new button** is added in `editor.py`, so that the generated files are not changed.
- `editor.ui` is only used to generate `editor_ui.py` and is no longer installed.

The tests run without a screen, with PySide6 on GitHub. They were also run with PyQt6. Someone
needs to try the window with a mouse before the beta.
