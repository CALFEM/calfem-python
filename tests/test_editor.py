"""Geometry in the geometry editor. The tests do not need a screen."""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import random
import runpy
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("qtpy")
try:
    import calfem.editor as cfe
except ImportError as error:
    pytest.skip("Qt can not be used: %s" % error, allow_module_level=True)

import matplotlib.pyplot as plt
from qtpy.QtCore import QPoint, QPointF, Qt
from qtpy.QtTest import QTest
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


def polygon(points, marker=0):
    g = cfg.Geometry()
    for point in points:
        g.point(point)
    for i in range(len(points)):
        g.spline([i, (i + 1) % len(points)], marker=10*i)
    g.surface(list(range(len(points))), marker=marker)
    return g


def square(size=100, **arguments):
    return polygon([[0, 0], [size, 0], [size, size], [0, size]], **arguments)


def crossing_lines():
    return polygon([[0, 0], [100, 100], [100, 0], [0, 100]])


def description(g, marker_dict=None):
    """Points, curves and regions with their markers, independent of the numbers they have"""
    names = {number: marker for marker, number in (marker_dict or {}).items()}
    points = {tuple(p[0]): names.get(p[2], p[2]) for p in g.points.values()}
    curves = {frozenset(tuple(g.points[i][0]) for i in c[1]): names.get(c[2], c[2])
              for c in g.curves.values()}
    regions = sorted((len(s[1]), len(s[2]), s[4]) for s in g.surfaces.values())
    return points, curves, regions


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


def test_geometry_in_3d(edit):
    g = square()
    g.point([0, 0, 1])
    with pytest.raises(ValueError, match="only edit geometries in 2D"):
        edit(g)


@pytest.mark.parametrize("size", [0.003, 0.1, 0.7, 1, 12.5, 100, 999, 25000])
def test_size(edit, size):
    """A square with side 0.1 was not returned, and one with side 1 was a dot in the window"""
    g = square(size, marker=3)
    assert description(*edit(g)) == description(g)


def test_random_polygons(edit):
    rng = random.Random(1)
    for _ in range(12):
        n = rng.randint(3, 8)
        size = 10**rng.uniform(-3, 4)
        g = cfg.Geometry()
        for i in range(n):
            angle = 2*np.pi*(i + rng.uniform(-0.3, 0.3))/n
            g.point([float(size*np.cos(angle)), float(size*np.sin(angle))],
                    marker=rng.choice([0, 900 + i]))
        for i in range(n):
            ends = [i, (i + 1) % n]
            rng.shuffle(ends)
            g.spline(ends, marker=rng.choice([0, 100 + i]))
        g.surface(list(range(n)), marker=rng.randint(1, 9))
        assert description(*edit(g)) == description(g)
        plt.close("all")


def test_regions_and_holes_keep_their_markers(edit):
    g = cfg.Geometry()
    for point in [[0, 0], [50, 0], [100, 0], [100, 100], [50, 100], [0, 100],
                  [10, 10], [30, 10], [30, 30], [10, 30]]:
        g.point(point)
    for line in [[0, 1], [1, 4], [4, 5], [5, 0], [1, 2], [2, 3], [3, 4]]:
        g.spline(line)
    for i in range(4):
        g.spline([6 + i, 6 + (i + 1) % 4], marker=5)
    g.pointMarker(7, 8)
    g.surface([0, 1, 2, 3], [[7, 8, 9, 10]], marker=2)
    g.surface([4, 5, 6, 1], marker=1)
    assert description(*edit(g)) == description(g)


def test_geometry_is_not_changed(edit):
    g = square(0.1)
    edit(g)
    assert g.points == square(0.1).points
    assert g.curves == square(0.1).curves


def test_settings_that_are_not_kept(edit):
    g = cfg.Geometry()
    for i, point in enumerate([[0, 0], [100, 0], [100, 100], [0, 100]]):
        g.point(point, el_size=0.1 if i == 0 else 1)
    for i in range(4):
        g.spline([i, (i + 1) % 4], el_on_curve=5)
    g.struct_surface([0, 1, 2, 3])
    with pytest.warns(UserWarning, match="el_size, el_on_curve, structured surfaces") as record:
        edit(g)
    warning = next(w for w in record if "does not keep" in str(w.message))
    assert Path(warning.filename).name == Path(__file__).name


def test_empty_window(edit):
    assert edit() == (None, {})


def test_window_stays_open_after_an_error(edit, monkeypatch):
    errors = []
    monkeypatch.setattr(cfe.EditorWindow, "intersection_error", lambda self: errors.append(1))
    window = cfe.EditorWindow()
    window.load_scene_from_g(crossing_lines())
    window.return_g = True
    assert not window.close()
    assert window.isVisible() and errors
    window.return_g = False
    assert window.close()


@pytest.mark.parametrize("button, clicks, points", [
    ("rectButton", [(-100, -80), (100, 60)], {(-100, 80), (100, 80), (100, -60), (-100, -60)}),
    ("polyButton", [(0, 0), (100, 0), (0, -80)], {(0, 0), (100, 0), (0, 80)}),
])
def test_draw_with_the_mouse(edit, app, button, clicks, points):
    """y is upwards in the geometry"""
    window = cfe.EditorWindow()
    window.resize(1200, 800)
    getattr(window, button).click()
    app.processEvents()
    view = window.graphicsView
    for x, y in clicks:
        position = view.mapFromScene(QPointF(x, y))
        QTest.mouseMove(view.viewport(), position)
        QTest.mouseClick(view.viewport(), Qt.LeftButton, Qt.NoModifier, position)
        app.processEvents()
    if button == "polyButton":
        QTest.mouseClick(view.viewport(), Qt.RightButton, Qt.NoModifier, position)
    g = window.scene.build_gmsh()
    assert {tuple(p[0][:2]) for p in g.points.values()} == points
    assert len(g.curves) == len(points)
    assert len(g.surfaces) == 1


def test_split_an_edge(edit, app):
    """Half of the edge lost its marker, and marker_dict had a number that was not used"""
    window = cfe.EditorWindow()
    window.resize(1200, 800)
    window.load_scene_from_g(square(marker=7))
    window.tabWidget.setCurrentIndex(1)
    window.splitEdgeButton.click()
    app.processEvents()

    # The right side has marker 10
    view = window.graphicsView
    position = view.mapFromScene(QPointF(100, -50))
    QTest.mouseMove(view.viewport(), position + QPoint(3, 0))
    QTest.mouseMove(view.viewport(), position)
    app.processEvents()
    QTest.mouseClick(view.viewport(), Qt.LeftButton, Qt.NoModifier, position)

    g = window.scene.build_gmsh()
    markers = window.scene.marker_dict
    assert set(markers) == {10, 20, 30}
    assert sorted(c[2] for c in g.curves.values()) == sorted([0] + [markers[m] for m in (10, 10, 20, 30)])
    right = [c for c in g.curves.values() if c[2] == markers[10]]
    assert all(g.points[i][0][0] == 100 for c in right for i in c[1])
    assert g.surfaces[0][4] == 7


def test_markers_of_a_deleted_polygon(edit):
    window = cfe.EditorWindow()
    window.load_scene_from_g(square())
    window.scene.delete_polygon(window.scene.poly_list[0], True)
    g = cfg.Geometry()
    for point in [[0, 0], [100, 0], [100, 100], [0, 100]]:
        g.point(point)
    for i in range(4):
        g.spline([i, (i + 1) % 4])
    g.surface([0, 1, 2, 3])
    window.load_scene_from_g(g)
    assert [c[2] for c in window.scene.build_gmsh().curves.values()] == [0, 0, 0, 0]


@pytest.mark.parametrize("size", [0.1, 100])
def test_save(edit, tmp_path, monkeypatch, size):
    """Save Mesh saved the geometry"""
    window = cfe.EditorWindow()
    window.load_scene_from_g(square(size, marker=4))
    window.scene.show_mesh()

    def save(action, name):
        path = str(tmp_path / name)
        monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *args, **options: (path, ""))
        action()
        return path

    coords, edof, _, _, element_markers = cfu.load_mesh(
        save(window.scene.on_save_mesh_action, "mesh.cfm")).create()
    assert coords.max() == pytest.approx(size)
    assert 20 < len(edof) < 100
    assert set(element_markers) == {4}

    script = runpy.run_path(save(window.scene.on_save_script_action, "geometry.py"))
    assert script["markers"] == window.scene.marker_dict
    assert description(script["g"], script["markers"]) == description(square(size, marker=4))
