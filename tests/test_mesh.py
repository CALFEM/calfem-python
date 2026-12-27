# -*- coding: utf-8 -*-
"""
Tests for the arrays that describe a mesh: coords, edof, dofs, bdofs and
element_markers. check_mesh_arrays can be used for the result of any mesher.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pytest

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import calfem.core as cfc
import calfem.geometry as cfg
import calfem.mesh as cfm

WIDTH, HEIGHT = 2.0, 1.0


def element_size(x):
    """Area or volume of an element with one row in x per node. Negative if the
    nodes are in the wrong order."""
    n, dim = x.shape
    if (n, dim) == (3, 2):
        return np.linalg.det(np.column_stack((np.ones(3), x)))/2
    if (n, dim) == (4, 3):
        return np.linalg.det(np.column_stack((np.ones(4), x)))/6
    shape = {(4, 2): cfc.shape2i4, (8, 2): cfc.shape2i8, (8, 3): cfc.shape3i8}[n, dim]
    return sum(np.linalg.det(shape(*point)[1] @ x)*w for *point, w in cfc.gauss_points(3, dim))


def check_mesh_arrays(mesh, dofs_per_node, nodes_per_element, dim, size):
    """Check what every mesher must return. size is the area or volume."""
    coords, edof, dofs, bdofs, element_markers = mesh
    n = len(coords)

    # coords and dofs have one row per node, and the dofs start with 1
    assert coords.shape == (n, dim) and coords.dtype == float
    assert dofs.tolist() == (np.arange(n*dofs_per_node) + 1).reshape(n, dofs_per_node).tolist()

    # edof has one row per element, with all dofs of node 1, then node 2 and so on
    assert edof.shape == (len(edof), nodes_per_element*dofs_per_node)
    assert np.issubdtype(edof.dtype, np.integer)
    nodes = (edof[:, ::dofs_per_node] - 1)//dofs_per_node
    assert (dofs[nodes].reshape(edof.shape) == edof).all()
    assert len(np.unique(nodes)) == n

    # The elements cover the geometry, with the nodes in the order of the CALFEM elements
    sizes = np.array([element_size(x) for x in coords[nodes]])
    assert (sizes > 0).all()
    np.testing.assert_allclose(sizes.sum(), size, rtol=1e-6)

    # bdofs has sorted lists of integers. The markers are numbers or names
    for marker, values in bdofs.items():
        assert type(marker) in (int, str)
        assert type(values) is list and all(type(value) is int for value in values)
        assert values == sorted(set(values)) and set(values) <= set(dofs.ravel().tolist())

    # One marker per element
    assert np.issubdtype(element_markers.dtype, np.integer)
    assert element_markers.shape == (len(edof),)


def two_rectangles(structured=False):
    """
    3---4---5
    | 7 | 8 |    Line 10 to the left and line 20 to the right
    0---1---2
    """
    g = cfg.Geometry()
    for y in (0, HEIGHT):
        for x in (0, WIDTH/2, WIDTH):
            g.point([x, y])
    option = {"el_on_curve": 3} if structured else {}
    for points, marker in [([0, 1], 0), ([1, 2], 0), ([2, 5], 20), ([5, 4], 0), ([4, 3], 0), ([3, 0], 10), ([1, 4], 0)]:
        g.spline(points, marker=marker, **option)
    surface = g.structuredSurface if structured else g.surface
    surface([0, 6, 4, 5], marker=7)
    surface([1, 2, 3, 6], marker=8)
    return g


def box(structured=True):
    g = cfg.Geometry()
    for z in (0, 1):
        for p in ([0, 0], [WIDTH, 0], [WIDTH, HEIGHT], [0, HEIGHT]):
            g.point([*p, z])
    option = {"el_on_curve": 2} if structured else {}
    for points in ([0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]):
        g.spline(points, **option)
    for i, lines in enumerate(([0, 1, 2, 3], [4, 5, 6, 7], [0, 9, 4, 8], [1, 10, 5, 9], [2, 11, 6, 10], [3, 8, 7, 11])):
        (g.structuredSurface if structured else g.surface)(lines, marker=100 + i)
    (g.structuredVolume if structured else g.volume)([0, 1, 2, 3, 4, 5], marker=90)
    return g


@pytest.mark.parametrize("structured", [False, True])
@pytest.mark.parametrize("dofs_per_node", [1, 2])
@pytest.mark.parametrize("el_type, nodes_per_element", [(2, 3), (3, 4), (16, 8)])
def test_arrays_in_2d(el_type, nodes_per_element, dofs_per_node, structured):
    mesh = cfm.create_mesh(two_rectangles(structured), el_type, 0.4, dofs_per_node)
    check_mesh_arrays(mesh, dofs_per_node, nodes_per_element, 2, WIDTH*HEIGHT)
    coords, edof, dofs, bdofs, element_markers = mesh
    assert edof.dtype == element_markers.dtype == np.int64

    # The boundaries have all dofs of the nodes on the lines
    assert bdofs[10] == dofs[np.isclose(coords[:, 0], 0)].ravel().tolist()
    assert bdofs[20] == dofs[np.isclose(coords[:, 0], WIDTH)].ravel().tolist()

    # The markers tell which rectangle the elements belong to
    assert set(element_markers) == {7, 8}
    left = (edof[element_markers == 7][:, ::dofs_per_node] - 1)//dofs_per_node
    assert coords[left][:, :, 0].max() <= WIDTH/2 + 1e-9


@pytest.mark.parametrize("dofs_per_node", [1, 3])
@pytest.mark.parametrize("el_type, nodes_per_element, structured", [(5, 8, True), (4, 4, False)])
def test_arrays_in_3d(el_type, nodes_per_element, structured, dofs_per_node):
    mesh = cfm.create_mesh(box(structured), el_type, 0.6, dofs_per_node)
    check_mesh_arrays(mesh, dofs_per_node, nodes_per_element, 3, WIDTH*HEIGHT)
    coords, edof, dofs, bdofs, element_markers = mesh
    assert bdofs[100] == dofs[np.isclose(coords[:, 2], 0)].ravel().tolist()
    assert set(element_markers) == {90}


@pytest.mark.parametrize("el_type", [4, 5])
def test_error_for_3d_elements_in_2d(el_type):
    with pytest.raises(ValueError, match="el_type=%d" % el_type):
        cfm.create_mesh(two_rectangles(), el_type)


def test_code_in_the_mesh_guide(capsys):
    page = (root_dir / "docs/docs/mesh_guide.md").read_text(encoding="utf-8")
    section = page[page.index("## What is a mesh?"):page.index("## Check the mesh in a figure")]
    arrays, loop, gmsh, nodes = re.findall(r"``` Python\n(.*?)```", section, re.DOTALL)

    variables = {}
    exec(arrays, variables)
    names = ["coords", "edof", "dofs", "bdofs", "element_markers"]
    check_mesh_arrays([variables[name] for name in names], 1, 4, 2, 2.0)
    exec(loop, variables)
    np.testing.assert_allclose(variables["a"].ravel(), [100, 25, 0, 100, 25, 0], atol=1e-10)

    # The same loop with the arrays from Gmsh
    exec(gmsh, variables)
    check_mesh_arrays([variables[name] for name in names], 1, 4, 2, 2.0)
    exec(loop, variables)
    middle = np.isclose(variables["coords"][:, 0], 1)
    np.testing.assert_allclose(variables["a"][middle], 25)

    exec(nodes, variables)
    assert (variables["coords"][variables["nodes"] - 1][:, 0] == 0).all()
