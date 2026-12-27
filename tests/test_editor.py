"""Geometry in the geometry editor. The tests do not need a screen."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest

pytest.importorskip("qtpy")
try:
    import calfem.editor as cfe
except ImportError as error:
    pytest.skip("Qt can not be used: %s" % error, allow_module_level=True)

import matplotlib.pyplot as plt
from qtpy.QtWidgets import QApplication, QFileDialog, QMessageBox

import calfem.geometry as cfg
import calfem.utils as cfu


@pytest.fixture(scope="module")
def app():
    return cfe.init_app()


@pytest.fixture
def edit(app, monkeypatch):
    """edit_geometry where the window is closed at once"""
    monkeypatch.setattr(QApplication, "exec_", lambda *args: QApplication.closeAllWindows(),
                        raising=False)
    yield cfe.edit_geometry
    for widget in app.topLevelWidgets():
        widget.close()
    plt.close("all")


def quarter_circle():
    g = cfg.Geometry()
    for point in [[0, 0], [100, 0], [0, 100]]:
        g.point(point)
    g.spline([0, 1])
    g.circle([1, 0, 2])
    g.spline([2, 0])
    g.surface([0, 1, 2])
    return g


def curved_side(curve):
    g = cfg.Geometry()
    for point in [[0, 0], [100, 0], [100, 100], [0, 100], [50, -30]]:
        g.point(point)
    getattr(g, curve)([0, 4, 1])
    for i in [1, 2, 3]:
        g.spline([i, (i + 1) % 4])
    g.surface([0, 1, 2, 3])
    return g


def square():
    g = cfg.Geometry()
    for point in [[0, 0], [100, 0], [100, 100], [0, 100]]:
        g.point(point)
    for i in range(4):
        g.spline([i, (i + 1) % 4], marker=10*i)
    g.surface([0, 1, 2, 3])
    return g


def test_straight_lines(edit):
    g, markers = edit(square())
    assert [p[0] for p in g.points.values()] == [p[0] for p in square().points.values()]
    assert [c[1] for c in g.curves.values()] == [[0, 1], [1, 2], [2, 3], [3, 0]]
    assert [c[2] for c in g.curves.values()] == [0] + [markers[m] for m in (10, 20, 30)]


@pytest.mark.parametrize("geometry, message", [
    (quarter_circle(), "curve 1 is a circle with 3 points"),
    (curved_side("spline"), "curve 0 is a spline with 3 points"),
    (curved_side("bspline"), "curve 0 is a bspline with 3 points"),
])
def test_curves_that_are_not_straight(edit, geometry, message):
    """An arc became a straight line, and a spline made the program hang"""
    with pytest.raises(ValueError, match=message):
        edit(geometry)


def test_file_with_a_curve(edit, tmp_path, monkeypatch):
    """The window shows the error if the geometry is opened with the button"""
    name = str(tmp_path / "circle.cfg")
    cfu.save_geometry(quarter_circle(), name)
    messages = []
    monkeypatch.setattr(QFileDialog, "exec_", lambda *args: True, raising=False)
    monkeypatch.setattr(QFileDialog, "selectedFiles", lambda *args: [name])
    monkeypatch.setattr(QMessageBox, "critical", lambda *args: messages.append(args[2]))
    window = cfe.EditorWindow()
    window.loadGeometryButton.click()
    assert window.scene.poly_list == []
    assert "curve 1 is a circle" in messages[0]
