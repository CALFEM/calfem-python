"""Functions that add several points or lines to a geometry."""

import doctest

import numpy as np
import pytest

import calfem.geometry as cfg

POINTS = [[0, 0], [2, 0], [0, 1]]


@pytest.mark.parametrize("convert", [list, np.array, tuple])
def test_add_points(convert):
    g, expected = cfg.Geometry(), cfg.Geometry()
    g.add_points(convert(POINTS))
    for point in POINTS:
        expected.point(point)
    assert g.points == expected.points
    assert not g.is3D


def test_add_points_with_all_arguments():
    g = cfg.Geometry()
    g.addPoints([[0, 0, 1], (2, 0, 1)], markers=[5, "end"], ids=[3, 7], elSizes=[0.1, 2])
    assert g.points == {3: [[0, 0, 1], 0.1, 5], 7: [[2, 0, 1], 2, "end"]}
    assert g.is3D


@pytest.mark.parametrize("arguments, message", [
    ({"points": [[0, 0], [1]]}, "points must have rows"),
    ({"points": [0, 0]}, "points must have rows"),
    ({"points": POINTS, "markers": [1]}, "markers has 1 values, but there are 3 points"),
    ({"points": POINTS, "ids": [1, 2]}, "ids has 2 values"),
    ({"points": POINTS, "elSizes": []}, "elSizes has 0 values"),
])
def test_add_points_with_wrong_input(arguments, message):
    g = cfg.Geometry()
    with pytest.raises(ValueError, match=message):
        g.add_points(**arguments)
    assert g.points == {}


@pytest.mark.parametrize("lines, markers", [
    ([[0, 1], [1, 2], [2, 0]], [0, 0, 0]),
    (np.array([[0, 1], [1, 2], [2, 0]]), [0, 0, 0]),
    (np.array([[0, 1, 10], [1, 2, 20], [2, 0, 0]]), [10, 20, 0]),
    ([[0, 1, "bottom"], (1, 2), [2, 0]], ["bottom", 0, 0]),
])
def test_splines(lines, markers):
    g = cfg.Geometry()
    g.splines(lines)
    assert [c[1] for c in g.curves.values()] == [[0, 1], [1, 2], [2, 0]]
    assert [c[2] for c in g.curves.values()] == markers


@pytest.mark.parametrize("lines", [[0, 1], [[0, 1, 2, 3]], [[0]]])
def test_splines_with_wrong_input(lines):
    with pytest.raises(ValueError, match="points must have rows"):
        cfg.Geometry().splines(lines)


@pytest.mark.parametrize("name", ["add_points", "splines"])
def test_docstring_example(name):
    runner = doctest.DocTestRunner()
    for test in doctest.DocTestFinder().find(getattr(cfg.Geometry, name), name):
        assert runner.run(test).failed == 0
