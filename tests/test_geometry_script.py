"""Geometry.to_script writes code that gives the same geometry."""

import doctest

import numpy as np
import pytest

import calfem.geometry as cfg


def square_with_a_hole():
    g = cfg.Geometry()
    for point in [[0, 0], [4, 0], [4, 3], [0, 3], [1, 1], [2, 1], [2, 2]]:
        g.point(point)
    g.point([1.5, 0.1], marker=3, el_size=0.25)
    for i in range(4):
        g.line([i, (i + 1) % 4], marker=["bottom", 2, 0, 4][i])
    for a, b in [[4, 5], [5, 6], [6, 4]]:
        g.line([a, b])
    g.surface([0, 1, 2, 3], [[4, 5, 6]], marker=7)
    return g


def curves():
    g = cfg.Geometry()
    for point in [[0, 0], [2, 0], [0, 1], [0, 2], [1, 1], [3, 1]]:
        g.point(point)
    g.circle([1, 0, 3], el_on_curve=5, el_distrib_type="bump", el_distrib_val=0.2)
    g.ellipse([1, 0, 1, 2])
    g.spline([0, 4, 5], marker=1)
    g.bspline([0, 4, 5, 1])
    g.bspline([0, 1])
    return g


def own_numbers():
    """The next number would be 0, so that all numbers must be in the code"""
    g = cfg.Geometry()
    for ID, point in zip([5, 1, 2, 8], [[0, 0], [1, 0], [1, 1], [0, 1]]):
        g.point(point, ID=ID)
    for ID, ends in zip([3, 0, 1, 2], [[5, 1], [1, 2], [2, 8], [8, 5]]):
        g.line(ends, ID=ID, el_on_curve=4)
    g.struct_surface([3, 0, 1, 2], ID=6, marker=1)
    return g


def box(structured):
    g = cfg.Geometry()
    for z in [0, 1]:
        for x, y in [[0, 0], [1, 0], [1, 1], [0, 1]]:
            g.point([x, y, z])
    for ends in [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4],
                 [0, 4], [1, 5], [2, 6], [3, 7]]:
        g.line(ends, el_on_curve=3 if structured else None)
    for lines in [[0, 1, 2, 3], [4, 5, 6, 7], [0, 9, 4, 8], [1, 10, 5, 9], [2, 11, 6, 10],
                  [3, 8, 7, 11]]:
        (g.struct_surface if structured else g.ruled_surface)(lines, marker=2)
    (g.struct_volume if structured else g.volume)([0, 1, 2, 3, 4, 5], marker=9)
    return g


@pytest.mark.parametrize("g", [square_with_a_hole(), curves(), own_numbers(), box(True),
                               box(False), cfg.Geometry()])
def test_same_geometry(g):
    variables = {"cfg": cfg}
    exec(g.to_script("model"), variables)
    new_g = variables["model"]
    for name in ["points", "curves", "surfaces", "volumes", "is3D"]:
        assert getattr(new_g, name) == getattr(g, name)


def test_numpy_numbers():
    g = cfg.Geometry()
    for x in np.linspace(0, 1, 3):
        g.point([x, np.float64(0.1)], marker=np.int64(2))
    g.spline(list(np.arange(3)))
    code = g.to_script()
    assert "g.point([0.5, 0.1], marker=2)" in code
    assert "g.spline([0, 1, 2])" in code


def test_docstring_example():
    runner = doctest.DocTestRunner()
    for test in doctest.DocTestFinder().find(cfg.Geometry.to_script, "to_script"):
        assert runner.run(test).failed == 0
