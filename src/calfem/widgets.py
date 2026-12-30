# -*- coding: utf-8 -*-
"""
CALFEM widgets for notebooks

Widgets that are used with interact from ipywidgets, in the same way as sliders.

Requires anywidget: pip install calfem-python[notebook]
"""

import copy
from pathlib import Path

import numpy as np

try:
    import anywidget
    import traitlets
    from ipywidgets import ValueWidget
except ImportError as e:
    raise ImportError(
        "calfem.widgets requires anywidget. "
        "Install it with: pip install calfem-python[notebook]"
    ) from e

from calfem.geometry import Geometry


class GeometryEditor(anywidget.AnyWidget, ValueWidget):
    """
    A drawing of a geometry that is changed with the mouse.

    Use it with interact, which calls a function each time the geometry has been
    changed. Drag a point to move it, or click it to type its coordinates.
    Double-click a line to add a point, and click it to change its marker.

    Parameters
    ----------
    g : Geometry
        Geometry in 2D with lines, splines and circles. It is not changed.
    move : dict, optional
        The points that can be moved, with the directions "x", "y" or "xy". For example
        {1: "x", 3: "xy"}. If it is left out all points can be moved, and points can be
        added and removed.
    grid : float, optional
        Distance between the lines of the grid that the points follow. Chosen from the
        size of the geometry if it is left out. Hold Alt to move a point freely.
    continuous_update : bool, optional
        False to wait until the mouse is released, which is the default. True to
        update the result while a point is moved.

    Attributes
    ----------
    value : Geometry
        The changed geometry. value.to_script() writes it as code.

    Raises
    ------
    ValueError
        If g is in 3D, has no points or has other types of curves, or if move or grid
        is wrong.

    Examples
    --------
    >>> import calfem.geometry as cfg
    >>> import calfem.widgets as cfw
    >>> from ipywidgets import interact
    >>> g = cfg.Geometry()
    >>> g.add_points([[0, 0], [2, 0], [0, 1]])
    >>> g.splines([[0, 1], [1, 2], [2, 0]])
    >>> def show(g):
    ...     print("Point 2 is at", g.points[2][0][:2])
    >>> editor = cfw.GeometryEditor(g, move={2: "y"})
    >>> interact(show, g=editor)                # doctest: +SKIP
    >>> editor.value
    Geometry with 3 points and 3 curves
    """

    _esm = Path(__file__).with_name("geometry_editor.js")
    _state = traitlets.Dict().tag(sync=True)
    _move = traitlets.Dict(allow_none=True, default_value=None).tag(sync=True)
    _grid = traitlets.Float().tag(sync=True)
    continuous_update = traitlets.Bool(False).tag(sync=True)
    value = traitlets.Any()
    description = traitlets.Unicode()       # interact in ipywidgets 7 writes the argument here

    def __init__(self, g, move=None, grid=None, continuous_update=False):
        if not isinstance(g, Geometry):
            raise ValueError("g must be a Geometry, but is %s" % type(g).__name__)
        if g.is3D or g.volumes:
            raise ValueError("g must be a geometry in 2D")
        if not g.points:
            raise ValueError("g has no points")
        for ID, curve in g.curves.items():
            if curve[0] not in ("Spline", "Circle"):
                raise ValueError("Curve %s in g is of the type %s, which can not be edited. "
                                 "Use lines, splines and circles" % (ID, curve[0]))
        if move is not None:
            for ID, directions in move.items():
                if ID not in g.points:
                    raise ValueError("move has point %s, which is not in g" % ID)
                if directions not in ("x", "y", "xy"):
                    raise ValueError('move must have "x", "y" or "xy" for point %s, but has %r' % (ID, directions))
            move = {str(ID): directions for ID, directions in move.items()}

        if grid is None:
            # 1, 2 or 5 times a power of 10, with 10 to 25 lines
            size = np.ptp([p[0][:2] for p in g.points.values()], axis=0).max() or 1.0
            power = 10.0**np.floor(np.log10(size/10))
            grid = max(k*power for k in (1, 2, 5) if k*power <= 1.0001*size/10)
        elif grid <= 0:
            raise ValueError("grid must be larger than 0, but is %s" % grid)

        self._original = copy.deepcopy(g)
        state = {
            "points": {str(ID): [float(x) for x in point[0][:2]] for ID, point in g.points.items()},
            # Lines with a given number of elements can not be divided
            "curves": {str(ID): {"type": curve[0], "points": [int(p) for p in curve[1]],
                                 "marker": curve[2], "fixed": curve[3] is not None}
                       for ID, curve in g.curves.items()},
            "surfaces": [{"id": ID, "outer": [int(c) for c in surface[1]],
                          "holes": [[int(c) for c in hole] for hole in surface[2]]}
                         for ID, surface in g.surfaces.items()]
        }
        super().__init__(_state=state, _move=move, _grid=float(grid),
                         continuous_update=continuous_update, value=copy.deepcopy(g))
        self.observe(self._changed, "_state")

    def _changed(self, change):
        """Make a geometry from the drawing. What the drawing does not have is kept from g."""
        original, state = self._original, change["new"]
        g = copy.deepcopy(original)
        curves = {int(ID): curve for ID, curve in state["curves"].items()}

        g.points = {}
        for ID, (x, y) in state["points"].items():
            ID = int(ID)
            coord = [x, y, 0]
            if ID in original.points:
                old_coord, el_size, marker = original.points[ID]
                if old_coord[0] == x and old_coord[1] == y:
                    coord = old_coord       # written in the same way in a script
            else:
                # A new point gets the element size of the points beside it
                beside = [original.points[p][1] for curve in curves.values() if ID in curve["points"]
                          for p in curve["points"] if p in original.points]
                el_size, marker = min(beside, default=1), 0
            g.points[ID] = [list(coord), el_size, marker]

        g.curves = {}
        for ID, curve in curves.items():
            elements = original.curves[ID][3:] if ID in original.curves else [None, None, None]
            g.curves[ID] = [curve["type"], list(curve["points"]), curve["marker"], *elements]

        for surface in state["surfaces"]:
            g.surfaces[surface["id"]][1:3] = [list(surface["outer"]),
                                              [list(hole) for hole in surface["holes"]]]

        # The next point or curve in a script gets a number that is free
        g._pointIDspecified = g._curveIDspecified = True
        self.value = g
