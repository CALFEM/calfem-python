"""
Edit a geometry in a notebook. Prototype, see ../geometry_widget.md

    interact(draw, g=GeometryEditor(g))

calls draw(g) each time the geometry has been changed, in the same way as with a slider.
"""

import copy
from pathlib import Path

import anywidget
import numpy as np
import traitlets
from ipywidgets import ValueWidget


class GeometryEditor(anywidget.AnyWidget, ValueWidget):
    """
    Drawing of a geometry where the points can be moved with the mouse.

    Parameters
    ----------
    g : Geometry
        Geometry in 2D. It is not changed.
    move : dict, optional
        Which points can be moved, for example {1: "x", 3: "xy"}. If it is left out, all points
        can be moved, and points can be added and removed.
    grid : float, optional
        Points are placed on a grid with this spacing.
    continuous_update : bool, optional
        True to update the result while the mouse is moved, and not only when it is released.

    Attributes
    ----------
    value : Geometry
        The changed geometry.
    """

    _esm = Path(__file__).with_suffix(".js")
    _state = traitlets.Dict().tag(sync=True)
    _move = traitlets.Dict(allow_none=True, default_value=None).tag(sync=True)
    _grid = traitlets.Float().tag(sync=True)
    continuous_update = traitlets.Bool(False).tag(sync=True)
    value = traitlets.Any()

    def __init__(self, g, move=None, grid=None, continuous_update=False):
        if g.is3D or g.volumes:
            raise ValueError("g must be a geometry in 2D")
        if not g.points:
            raise ValueError("g has no points")
        for ID, curve in g.curves.items():
            if curve[0] not in ("Spline", "Circle"):
                raise ValueError("Curve %s in g is of the type %s, which can not be edited" % (ID, curve[0]))
        for ID, directions in (move or {}).items():
            if ID not in g.points or directions not in ("x", "y", "xy"):
                raise ValueError('move must be a dict such as {1: "x"}, with points in g')

        if grid is None:
            size = np.ptp([p[0][:2] for p in g.points.values()], axis=0).max()
            grid = float("1e%d" % np.floor(np.log10(size/10)))
            grid *= max(k for k in (1, 2, 5) if k*grid <= size/10)

        self._original = copy.deepcopy(g)
        state = {
            "points": {str(ID): [float(x) for x in p[0][:2]] for ID, p in g.points.items()},
            "curves": {str(ID): {"type": c[0], "points": [int(p) for p in c[1]], "marker": c[2],
                                 "fixed": c[3] is not None}
                       for ID, c in g.curves.items()},
            "surfaces": [{"id": ID, "outer": list(s[1]), "holes": [list(h) for h in s[2]]}
                         for ID, s in g.surfaces.items()]}
        super().__init__(_state=state, _move=None if move is None else {str(k): v for k, v in move.items()},
                         _grid=grid, continuous_update=continuous_update, value=copy.deepcopy(g))
        self.observe(self._changed, "_state")

    def _changed(self, change):
        """Put the changes in a copy of the original, so that everything else in it is kept."""
        old, state = self._original, change["new"]
        g = copy.deepcopy(old)
        curves = {int(ID): c for ID, c in state["curves"].items()}

        g.points = {}
        for ID, (x, y) in state["points"].items():
            ID = int(ID)
            if ID in old.points:
                _, el_size, marker = old.points[ID]
            else:
                near = [old.points[p][1] for c in curves.values() if ID in c["points"]
                        for p in c["points"] if p in old.points]
                el_size, marker = min(near, default=1), 0
            g.points[ID] = [[x, y, 0], el_size, marker]

        g.curves = {ID: [c["type"], list(c["points"]), c["marker"]]
                    + (list(old.curves[ID][3:]) if ID in old.curves else [None, None, None])
                    for ID, c in curves.items()}
        for s in state["surfaces"]:
            g.surfaces[s["id"]][1:3] = [list(s["outer"]), [list(h) for h in s["holes"]]]
        self.value = g
