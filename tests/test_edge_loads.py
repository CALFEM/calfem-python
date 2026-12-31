# -*- coding: utf-8 -*-
"""
Tests for loads along edges: edge2f, boundary_edof, apply_edge_load and
apply_traction_linear_element.
"""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import matplotlib
matplotlib.use("Agg")

import numpy as np
import pytest

import calfem.core as cfc
import calfem.geometry as cfg
import calfem.mesh as cfm
import calfem.structured as cfst
import calfem.utils as cfu


def plane_element(ex, ey, D):
    """Stiffness of a plane stress element with 3, 4 or 8 nodes and thickness 1."""
    if len(ex) == 3:
        return cfc.plante(ex, ey, [1, 1], D)
    if len(ex) == 4:
        return cfc.plani4e(ex, ey, [1, 1, 2], D)

    Ke = np.zeros((16, 16))
    coords = np.array([ex, ey]).T
    for xsi, eta, w in cfc.gauss_points(3, 2):
        N, dNr = cfc.shape2i8(xsi, eta)
        JT = dNr @ coords
        dNx = np.linalg.solve(JT, dNr)
        B = np.zeros((3, 16))
        B[0, 0::2] = dNx[0]
        B[1, 1::2] = dNx[1]
        B[2, 0::2] = dNx[1]
        B[2, 1::2] = dNx[0]
        Ke += B.T @ D @ B * np.linalg.det(JT)*w
    return Ke


def solve(coords, edof, dofs, f, fixed, v):
    D = cfc.hooke(1, 1.0, v)
    K = np.zeros((dofs.size, dofs.size))
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    for eltopo, elx, ely in zip(edof, ex, ey):
        K = cfc.assem(eltopo, K, plane_element(elx, ely, D))
    a, _ = cfc.solveq(K, f, np.array(fixed), np.zeros(len(fixed)))
    return a


# ----- edge2f -------------------------------------------------------

@pytest.mark.parametrize("ex, ey", [([1, 4], [2, 6]), ([1, 4, 2.5], [2, 6, 4])])
def test_total_load_and_moment(ex, ey):
    """The load on a side with length 5 has the right sum and is centered on the side."""
    q = np.array([3.0, -7.0])
    fe = cfc.edge2f(ex, ey, q).reshape(-1, 2)

    np.testing.assert_allclose(fe.sum(axis=0), 5*q)
    np.testing.assert_allclose(np.array([ex, ey]) @ fe, np.outer([2.5, 4.0], 5*q))


def test_curved_side():
    """The length of a side with 3 nodes on a circle is close to the length of the arc."""
    angle = np.array([0, np.pi/4, np.pi/8])
    fe = cfc.edge2f(np.cos(angle), np.sin(angle), 1.0)
    assert fe.sum() == pytest.approx(np.pi/4, rel=1e-3)


def test_edge2f_input():
    expected = cfc.edge2f([0, 1], [0, 1], [2.0, 3.0])
    assert expected.shape == (4, 1)
    np.testing.assert_array_equal(
        cfc.edge2f(np.array([0, 1]), np.array([0, 1]), np.array([[2], [3]])), expected)

    with pytest.raises(ValueError, match="2 or 3 nodes, but have 4"):
        cfc.edge2f([0, 1, 2, 3], [0, 0, 0, 0], 1.0)


# ----- Known solutions ----------------------------------------------

@pytest.mark.parametrize("el_type", [2, 3, 16])
@pytest.mark.parametrize("y", [[0, 1, 2, 3, 4], [0, 0.5, 1, 2.5, 4]])
def test_bar_in_tension(el_type, y):
    """The displacement is exact in all nodes, also when the sides have different length."""
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh(np.linspace(0, 8, 9), y, el_type, 2)
    f = np.zeros((dofs.size, 1))
    cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "right", [2.0, 0.0])

    a = solve(coords, edof, dofs, f, bdofs["left"][::2] + [2], v=0.0)
    np.testing.assert_allclose(a[dofs[:, 0] - 1, 0], 2*coords[:, 0], atol=1e-10)


@pytest.mark.parametrize("el_type, error", [(3, 5e-3), (16, 1e-3)])
def test_pipe_with_pressure(el_type, error):
    """The loop with the normal of each side"""
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh(
        np.linspace(1, 2, 7), np.linspace(0, np.pi/2, 13), el_type, 2)
    r, angle = coords.T
    coords = np.column_stack((r*np.cos(angle), r*np.sin(angle)))

    f = np.zeros((dofs.size, 1))
    edges = cfu.boundary_edof(edof, coords, dofs, bdofs, "left")
    for eltopo, elx, ely in zip(edges, *cfc.coordxtr(edges, coords, dofs)):
        dx = elx[1] - elx[0]
        dy = ely[1] - ely[0]
        normal = np.array([dy, -dx])/np.sqrt(dx**2 + dy**2)
        f[eltopo - 1] += cfc.edge2f(elx, ely, -1.0*normal)

    a = solve(coords, edof, dofs, f, bdofs["bottom"][1::2] + bdofs["top"][::2], v=0.3)
    u = np.linalg.norm(a.reshape(-1, 2)[np.isclose(r, 1)], axis=1)
    np.testing.assert_allclose(u, 5/3 + 0.3, rtol=error)


@pytest.mark.parametrize("el_type", [2, 3])
def test_heat_flow_through_wall(el_type):
    """The heat 6 per length into a wall with length 2 and conductivity 3"""
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 0.5, 2], [0, 1, 1.5], el_type)
    K = np.zeros((dofs.size, dofs.size))
    f = np.zeros((dofs.size, 1))
    for eltopo, elx, ely in zip(edof, *cfc.coordxtr(edof, coords, dofs)):
        element = cfc.flw2te if el_type == 2 else cfc.flw2i4e
        ep = [1.0] if el_type == 2 else [1.0, 2]
        K = cfc.assem(eltopo, K, element(elx, ely, ep, 3*np.eye(2)))

    cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "right", 6.0)
    a, _ = cfc.solveq(K, f, np.array(bdofs["left"]))
    np.testing.assert_allclose(a[:, 0], 2*coords[:, 0], atol=1e-12)


# ----- Sides on a boundary ------------------------------------------

def geometry():
    """Two squares beside each other, with marker 9 on the line between them."""
    g = cfg.Geometry()
    for point in [[0, 0], [1, 0], [2, 0], [2, 1], [1, 1], [0, 1]]:
        g.point(point)
    g.line([0, 1])
    g.line([1, 2])
    g.line([2, 3], marker=5)
    g.line([3, 4], marker=7)
    g.line([4, 5], marker=7)
    g.line([5, 0])
    g.line([1, 4], marker=9)
    g.surface([0, 6, 4, 5])
    g.surface([1, 2, 3, 6])
    return g


def gmsh_mesh(g, el_type, dofs_per_node=2):
    return cfm.GmshMesh(g, el_type=el_type, dofs_per_node=dofs_per_node, el_size_factor=0.3,
                        return_boundary_elements=True).create()


@pytest.mark.parametrize("el_type", [2, 3, 9, 16])
def test_same_sides_as_gmsh(el_type):
    coords, edof, dofs, bdofs, _, lines = gmsh_mesh(geometry(), el_type)

    for marker in [0, 5, 7]:
        edges = cfu.boundary_edof(edof, coords, dofs, bdofs, marker)
        nodes = (edges[:, 1::2]//2).tolist()
        expected = [line["node-number-list"] for line in lines[marker]]
        assert sorted(sorted(n) for n in nodes) == sorted(sorted(n) for n in expected)

        # The node in the middle is the last one in both
        if el_type in [9, 16]:
            assert sorted(n[2] for n in nodes) == sorted(n[2] for n in expected)

    with pytest.raises(ValueError, match="use apply_traction_linear_element"):
        cfu.boundary_edof(edof, coords, dofs, bdofs, 9)


@pytest.mark.parametrize("el_type", [2, 3, 16])
def test_direction(el_type):
    """The sides are counterclockwise like the elements"""
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1, 2], el_type)
    direction = {"bottom": [1, 0], "right": [0, 1], "top": [-1, 0], "left": [0, -1]}

    for side, expected in direction.items():
        edges = cfu.boundary_edof(edof, coords, dofs, bdofs, side)
        assert len(edges) == 2
        for edge in edges:
            np.testing.assert_allclose(coords[edge[1] - 1] - coords[edge[0] - 1], expected)


def test_sides_of_a_box():
    coords, edof, dofs, bdofs, _ = cfst.box_mesh([0, 1, 2], [0, 1, 2, 3], [0, 1, 2], 3)
    normal = {"left": [-1, 0, 0], "right": [1, 0, 0], "front": [0, -1, 0],
              "back": [0, 1, 0], "bottom": [0, 0, -1], "top": [0, 0, 1]}

    for side, expected in normal.items():
        edges = cfu.boundary_edof(edof, coords, dofs, bdofs, side)
        assert edges.shape == (4 if side in ["front", "back"] else 6, 12)
        for corner in coords[edges[:, ::3]//3]:
            np.testing.assert_allclose(
                np.cross(corner[1] - corner[0], corner[2] - corner[1]), expected)


def test_sides_of_a_tetrahedron():
    coords = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    dofs = np.array([[1], [2], [3], [4]])
    edges = cfu.boundary_edof([[1, 2, 3, 4]], coords, dofs, {"all": [1, 2, 3, 4]}, "all")

    assert len(edges) == 4
    for corner in coords[edges - 1]:
        normal = np.cross(corner[1] - corner[0], corner[2] - corner[0])
        assert normal @ (corner[0] - [0.1, 0.1, 0.1]) > 0


def test_lists():
    """A mesh written by hand"""
    edges = cfu.boundary_edof([[1, 2, 5, 4], [2, 3, 6, 5]],
                              [[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]],
                              [[1], [2], [3], [4], [5], [6]], {10: [1, 4], 20: [3, 6]}, 20)
    np.testing.assert_array_equal(edges, [[3, 6]])


def test_boundary_edof_errors():
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1, 2])

    with pytest.raises(ValueError, match="marker 'rigth' is not in bdofs.*'left', 'right'"):
        cfu.boundary_edof(edof, coords, dofs, bdofs, "rigth")
    for wrong in ([5], [2, 5, 8], bdofs["left"] + [5], []):
        with pytest.raises(ValueError, match="nodes that are not on an element side"):
            cfu.boundary_edof(edof, coords, dofs, {"wrong": wrong}, "wrong")
    with pytest.raises(ValueError, match="elements with 5 nodes in 2D"):
        cfu.boundary_edof([[1, 2, 3, 4, 5]], coords, dofs, bdofs, "left")


# ----- apply_edge_load and apply_traction_linear_element ------------

@pytest.mark.parametrize("el_type", [2, 3, 9, 16])
@pytest.mark.parametrize("dofs_per_node, q", [(1, 5.0), (2, [3.0, -4.0])])
def test_same_load(el_type, dofs_per_node, q):
    """Both functions give the same load on the outside, and the right total"""
    coords, edof, dofs, bdofs, _, lines = gmsh_mesh(geometry(), el_type, dofs_per_node)

    for marker, length in [(5, 1.0), (7, 2.0)]:
        f = np.zeros((dofs.size, 1))
        cfu.apply_edge_load(edof, coords, dofs, bdofs, f, marker, q)
        np.testing.assert_allclose(f[dofs - 1, 0].sum(axis=0), length*np.atleast_1d(q))

        f_lines = np.zeros((dofs.size, 1))
        cfu.apply_traction_linear_element(lines, coords, dofs, f_lines, marker, q)
        np.testing.assert_allclose(f_lines, f, atol=1e-14)


def test_line_inside_the_model():
    coords, _, dofs, _, _, lines = gmsh_mesh(geometry(), 16)
    f = np.zeros((dofs.size, 1))
    cfu.apply_traction_linear_element(lines, coords, dofs, f, 9, [3.0, 0.0])

    assert f.sum() == pytest.approx(3.0)
    loaded = f[:, 0].reshape(-1, 2).any(axis=1)
    np.testing.assert_allclose(coords[loaded, 0], 1.0)


def test_adds_to_f_with_one_or_two_dimensions():
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1], dofs_per_node=2)
    f = np.ones((dofs.size, 1))
    f_1d = np.ones(dofs.size)
    for load in (f, f_1d):
        cfu.apply_edge_load(edof, coords, dofs, bdofs, load, "top", [0, 1])

    np.testing.assert_allclose(f_1d, f[:, 0])
    np.testing.assert_allclose(f_1d[dofs[3:, 1] - 1], [1.5, 2.0, 1.5])


def test_marked_point_on_the_line():
    """A marked point with the same marker used to remove the whole load"""
    g = cfg.Geometry()
    g.point([0, 0])
    g.point([1, 0], marker=5)
    g.point([1, 1])
    g.point([0, 1], marker=6)
    g.line([0, 1])
    g.line([1, 2], marker=5)
    g.line([2, 3])
    g.line([3, 0])
    g.surface([0, 1, 2, 3])
    coords, _, dofs, _, _, lines = gmsh_mesh(g, 3)
    assert 15 in [element["elm-type"] for element in lines[5]]

    f = np.zeros((dofs.size, 1))
    cfu.apply_traction_linear_element(lines, coords, dofs, f, 5, [3.0, 0.0])
    assert f.sum() == pytest.approx(3.0)

    with pytest.raises(ValueError, match="marker 6 has no lines"):
        cfu.apply_traction_linear_element(lines, coords, dofs, f, 6, [3.0, 0.0])


def test_load_errors():
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1], [0, 1], dofs_per_node=2)
    f = np.zeros((dofs.size, 1))
    line = {"elm-type": 1, "node-number-list": [1, 2]}

    with pytest.raises(ValueError, match="one value for each dof in a node, 2, but has 1"):
        cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "top", 5.0)
    with pytest.raises(ValueError, match="one value for each dof in a node, 2, but has 1"):
        cfu.apply_traction_linear_element({5: [line]}, coords, dofs, f, 5, 5.0)
    with pytest.raises(ValueError, match="marker 4 is not in boundaryElements"):
        cfu.apply_traction_linear_element({5: [line]}, coords, dofs, f, 4, [1, 0])
    with pytest.raises(ValueError, match="elements of type 26"):
        cfu.apply_traction_linear_element({5: [{**line, "elm-type": 26}]}, coords, dofs, f, 5, [1, 0])
    assert not f.any()

    box = cfst.box_mesh([0, 1], [0, 1], [0, 1], 3)
    with pytest.raises(ValueError, match="2D models"):
        cfu.apply_edge_load(box[1], box[0], box[2], box[3], np.zeros((24, 1)), "top", [0, 0, 1])


def test_pipe_example(capsys, monkeypatch):
    monkeypatch.setenv("CFV_NO_BLOCK", "YES")
    exec((root_dir / "examples/exs_pipe_pressure.py").read_text(encoding="utf-8"), {})
    values = [float(x) for x in re.findall(r"\d+\.\d{5}", capsys.readouterr().out)]

    error = np.abs(np.array(values[1:])/values[0] - 1)
    assert len(error) == 3
    assert (error[1:] < error[:-1]/3).all()
    assert error[-1] < 2e-3


def test_code_in_the_mesh_guide():
    page = (root_dir / "docs/docs/mesh_guide.md").read_text(encoding="utf-8")
    section = page[page.index("## Loads along an edge"):page.index("## Required modules")]
    code = re.findall(r"``` Python\n(.*?)```", section, re.DOTALL)
    assert len(code) == 3
    variables = {"np": np, "cfc": cfc, "cfst": cfst, "cfu": cfu}
    loads = []
    for block in code:
        exec(block, variables)
        loads.append(variables["f"])

    np.testing.assert_allclose(loads[0].sum(), -2000)
    np.testing.assert_allclose(loads[1], loads[0])
    np.testing.assert_allclose(loads[2].sum(), -1000)
