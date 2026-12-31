# -*- coding: utf-8 -*-
"""
Tests that a mesh with quads covers the whole geometry.

Gmsh joins triangles in pairs to make quads. Triangles that are left over used to
be dropped without a message, so that the mesh had holes.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.geometry as cfg
import calfem.mesh as cfm

TRIANGLE = [[0, 0], [5, 0], [2.5, 4]]
L_SHAPE = [[0, 0], [3, 0], [3, 1], [1, 1], [1, 3], [0, 3]]
QUAD = [[0, 0], [4, 0], [4, 3], [0, 2]]
HOLE = [[1, 0.7], [2, 0.7], [2, 1.5]]


def make_geometry(points, hole=()):
    g = cfg.Geometry()
    for point in [*points, *hole]:
        g.point(point)
    n = len(points)
    for i in range(n):
        g.spline([i, (i + 1) % n], marker=1)
    for i in range(len(hole)):
        g.spline([n + i, n + (i + 1) % len(hole)], marker=2)
    if hole:
        g.surface(list(range(n)), [list(range(n, n + len(hole)))], marker=9)
    else:
        g.surface(list(range(n)), marker=9)
    return g


def areas(x, y):
    """Area of polygons with one row of coordinates each, positive if counterclockwise."""
    return 0.5*np.sum(x*np.roll(y, -1, axis=1) - y*np.roll(x, -1, axis=1), axis=1)


def polygon_area(points):
    x, y = np.array(points, dtype=float).T
    return areas(x[None], y[None])[0]


@pytest.mark.parametrize("points, hole", [(TRIANGLE, []), (L_SHAPE, []), (QUAD, HOLE)])
@pytest.mark.parametrize("el_type, corners", [(2, 3), (3, 4), (16, 4)])
@pytest.mark.parametrize("size", [0.2, 0.5, 2])
def test_mesh_covers_the_geometry(points, hole, el_type, corners, size):
    mesh = cfm.GmshMeshGenerator(make_geometry(points, hole), el_type, size, 2)
    coords, edof, dofs, bdofs, elementmarkers = mesh.create()

    nodes = (edof[:, 1::2] // 2) - 1
    x, y = coords[nodes[:, :corners]].transpose(2, 0, 1)
    A = areas(x, y)
    assert (A > 0).all()

    expected = polygon_area(points) - (polygon_area(hole) if hole else 0)
    np.testing.assert_allclose(A.sum(), expected)

    # All nodes belong to an element, and only the lines are boundaries
    assert len(np.unique(nodes)) == len(coords)
    assert set(bdofs) == ({1, 2} if hole else {1})
    assert set(elementmarkers) == {9}


def test_error_if_elements_of_another_type_are_left(tmp_path):
    # Without Mesh.RecombineAll Gmsh only makes quads in the first of these squares
    geo_file = tmp_path / "squares.geo"
    geo_file.write_text("""
        Point(1) = {0, 0, 0, 1}; Point(2) = {1, 0, 0, 1}; Point(3) = {1, 1, 0, 1};
        Point(4) = {0, 1, 0, 1}; Point(5) = {2, 0, 0, 1}; Point(6) = {2, 1, 0, 1};
        Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
        Line(5) = {2, 5}; Line(6) = {5, 6}; Line(7) = {6, 3};
        Line Loop(1) = {1, 2, 3, 4}; Plane Surface(1) = {1};
        Line Loop(2) = {5, 6, 7, -2}; Plane Surface(2) = {2};
        Recombine Surface {1};
    """)
    with pytest.raises(ValueError, match="el_type"):
        cfm.GmshMeshGenerator(str(geo_file), el_type=3).create()
