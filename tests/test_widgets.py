# -*- coding: utf-8 -*-
"""
Test the geometry editor for notebooks. The drawing is in JavaScript, and is tested with a mouse
in Chrome by docs/exercises/run_in_browser.py.
"""

import copy
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import pytest

pytest.importorskip("anywidget")

import calfem.geometry as cfg
import calfem.widgets as cfw


def plate():
    """A quarter of a plate with a hole."""
    g = cfg.Geometry()
    g.add_points([[0, 0], [30, 0], [200, 0], [200, 100], [0, 100], [0, 30]], elSizes=[1, 5, 20, 20, 20, 5])
    g.line([1, 2], marker=1)
    g.line([2, 3], marker=3)
    g.line([3, 4])
    g.line([4, 5], marker=2, el_on_curve=7)
    g.circle([5, 0, 1])
    g.surface([0, 1, 2, 3, 4], marker=8)
    return g


def changed(editor, change):
    """What happens when the drawing sends a change."""
    state = copy.deepcopy(editor._state)
    change(state)
    editor._state = state
    return editor.value


def test_the_value_is_the_same_geometry():
    g = plate()
    editor = cfw.GeometryEditor(g)
    assert editor.value is not g
    for name in ["points", "curves", "surfaces"]:
        assert getattr(editor.value, name) == getattr(g, name)
    # Also after a change that is taken back
    changed(editor, lambda state: state["points"].update({"2": [190, 0]}))
    value = changed(editor, lambda state: state["points"].update({"2": [200, 0]}))
    assert value.to_script() == g.to_script()


def test_move_a_point():
    g = plate()
    editor = cfw.GeometryEditor(g)
    value = changed(editor, lambda state: state["points"].update({"3": [220, 110.5]}))
    assert value.points[3] == [[220, 110.5, 0], 20, 0]
    assert g.points[3] == [[200, 100, 0], 20, 0]
    assert value.curves == g.curves and value.surfaces == g.surfaces


def test_divide_a_line_and_change_a_marker():
    editor = cfw.GeometryEditor(plate())

    def change(state):
        state["points"]["6"] = [100, 0]
        state["curves"]["0"]["points"] = [1, 6]
        state["curves"]["5"] = {"type": "Spline", "points": [6, 2], "marker": 1, "fixed": False}
        state["surfaces"][0]["outer"] = [0, 5, 1, 2, 3, 4]
        state["curves"]["1"]["marker"] = 9

    value = changed(editor, change)
    assert value.points[6] == [[100, 0, 0], 5, 0]       # the smallest size beside it
    assert value.curves[5] == ["Spline", [6, 2], 1, None, None, None]
    assert value.curves[1][2] == 9
    assert value.curves[3][3] == 7                      # elements on the curve
    assert value.surfaces[0][1] == [0, 5, 1, 2, 3, 4] and value.surfaces[0][4] == 8

    # A script can continue with the geometry
    value.point([1, 1])
    value.line([6, 7])
    assert list(value.points) == [0, 1, 2, 3, 4, 5, 6, 7] and list(value.curves)[-1] == 6


def test_the_changed_geometry_can_be_meshed():
    import calfem.mesh as cfm
    editor = cfw.GeometryEditor(plate())
    value = changed(editor, lambda state: state["points"].update({"3": [200, 150]}))
    coords, edof, dofs, bdofs, _ = cfm.GmshMesh(value, el_type=2, dofs_per_node=2).create()
    assert coords[:, 1].max() == pytest.approx(150)


def test_interact_calls_the_function():
    from ipywidgets import interactive
    called = []
    editor = cfw.GeometryEditor(plate())

    def draw(g):
        called.append(g.points[2][0][0])

    widget = interactive(draw, g=editor)
    widget.update()
    called.clear()
    changed(editor, lambda state: state["points"].update({"2": [150, 0]}))
    assert called == [150]


@pytest.mark.parametrize("size, grid", [(200, 20), (1, 0.1), (0.3, 0.02), (45, 2), (99, 5)])
def test_grid(size, grid):
    g = cfg.Geometry()
    g.add_points([[0, 0], [size, size/2]])
    assert cfw.GeometryEditor(g)._grid == pytest.approx(grid)
    assert cfw.GeometryEditor(g, grid=3)._grid == 3


def test_errors():
    with pytest.raises(ValueError, match="g must be a Geometry, but is list"):
        cfw.GeometryEditor([[0, 0]])
    with pytest.raises(ValueError, match="no points"):
        cfw.GeometryEditor(cfg.Geometry())
    with pytest.raises(ValueError, match="move has point 9"):
        cfw.GeometryEditor(plate(), move={9: "x"})
    with pytest.raises(ValueError, match='"x", "y" or "xy" for point 1, but has \'z\''):
        cfw.GeometryEditor(plate(), move={1: "z"})
    with pytest.raises(ValueError, match="grid must be larger than 0"):
        cfw.GeometryEditor(plate(), grid=0)
    g = cfg.Geometry()
    g.point([0, 0, 1])
    with pytest.raises(ValueError, match="2D"):
        cfw.GeometryEditor(g)
    g = plate()
    g.bspline([1, 2, 3])
    with pytest.raises(ValueError, match="Curve 5 in g is of the type BSpline"):
        cfw.GeometryEditor(g)
