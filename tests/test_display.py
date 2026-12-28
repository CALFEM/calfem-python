# -*- coding: utf-8 -*-
"""
Test disp_matrix, disp_array and disp_mesh, the text for geometries and draw_matrix.
The docstrings of the functions also have examples that are tested.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from scipy.sparse import csr_matrix, lil_matrix

import calfem.geometry as cfg
import calfem.mesh as cfm
import calfem.structured as cfst
import calfem.utils as cfu
import calfem.vis_mpl as cfv

K = np.array([[2e6, -1e6, 0], [-1e6, 3.5e6, 1e-9], [0, 1e-9, 5]])


@pytest.fixture
def shown(monkeypatch):
    """What the functions display, as (text, html)."""
    outputs = []
    monkeypatch.setattr(cfu, "_display", lambda *output: outputs.append(output))
    return outputs


# ------------------------------------------------------- disp_matrix

@pytest.mark.parametrize("matrix", [K, K.tolist(), lil_matrix(K), csr_matrix(K)])
def test_matrix(shown, matrix):
    cfu.disp_matrix(matrix)
    assert [line.split() for line in shown[0][0].split("\n")] == [
        ["10^6", "x", "1", "2", "3"], ["1", "2", "-1", "0"], ["2", "-1", "3.5", "0"],
        ["3", "0", "0", "5e-06"]]


def test_matrix_without_factor(shown):
    cfu.disp_matrix([[9999.7, 0.012345], [1e-14, 0]], digits=3)
    assert [line.split() for line in shown[0][0].split("\n")] == [
        ["1", "2"], ["1", "10000", "0.0123"], ["2", "0", "0"]]


@pytest.mark.parametrize("matrix", [[[0.0]], [[np.nan]], np.zeros((20, 20))])
def test_matrix_without_values(shown, matrix):
    cfu.disp_matrix(matrix)
    assert len(shown[0][0].split("\n")) == len(matrix) + 1


def test_prescribed_dofs_are_gray(shown):
    cfu.disp_matrix(K, dofs=[4, 7, 9], bc=[1, 7])
    rows = shown[0][1].split("<tr")[2:]
    gray = [["background:rgba" in cell for cell in row.split("<td")[1:]] for row in rows]
    assert gray == [[False, True, False], [True, True, True], [False, True, False]]


def colors(html):
    """The colors of the cells in a table, one row for each row in the matrix."""
    def color(cell):
        return "blue" if "rgba(37" in cell else "gray" if "rgba(128" in cell else ""
    return [[color(cell) for cell in row.split("<td")[1:]] for row in html.split("<tr")[2:]]


def test_marked_dofs(shown):
    cfu.disp_matrix(K, dofs=[4, 7, 9], mark=[9, 4])
    text, html = shown[0]
    assert rows(text) == [["10^6", "x", "4", "7", "9"], ["4", "[2]", "-1", "[0]"],
                          ["7", "-1", "3.5", "0"], ["9", "[0]", "0", "[5e-06]"]]
    assert colors(html) == [["blue", "", "blue"], ["", "", ""], ["blue", "", "blue"]]


@pytest.mark.parametrize("shape", [(3, 1), (3,), (1, 3)])
def test_matrix_and_load(shown, shape):
    f = np.array([0, 2e4, 1e-9]).reshape(shape)
    cfu.disp_matrix(K, f=f, mark=[2, 3], bc=[1, 2])
    text, html = shown[0]
    lines = [line.split("|") for line in text.split("\n")]
    assert [right.strip() for _, right in lines] == ["10^3 x f", "0", "[20]", "[0]"]
    assert len({len(left) for left, _ in lines}) == 1
    assert [row[-1] for row in colors(html)] == ["gray", "blue", "blue"]
    assert "10<sup>3</sup> &times; f" in html


def test_a_step_without_marks(shown):
    cfu.disp_matrix(K, mark=[])
    cfu.disp_matrix(K)
    assert shown[0] == shown[1]


@pytest.mark.parametrize("arguments, message", [
    ({"A": K, "mark": [2, 4]}, "mark has dof 4"),
    ({"A": K, "dofs": [4, 7, 9], "mark": [1]}, "mark has dof 1"),
    ({"A": K, "f": [1, 2]}, "f must have one number for each row"),
    ({"A": np.zeros((2, 3))}, "A must be a square"), ({"A": [1, 2]}, "A must be a square"),
    ({"A": np.zeros((0, 0))}, "A has no rows"),
    ({"A": np.eye(21)}, "draw_matrix"), ({"A": lil_matrix((21, 21))}, "draw_matrix"),
    ({"A": K, "dofs": [1, 2]}, "dofs must"),
])
def test_matrix_input(arguments, message):
    with pytest.raises(ValueError, match=message):
        cfu.disp_matrix(**arguments)


# ------------------------------------------------------- disp_array

def rows(table):
    return [line.split() for line in table.split("\n")]


def test_array_numbers():
    table = cfu.str_disp_array([[1.0, 2.0], [3.0, 4.0]], ["x"], ".1f", "plain", number="dof")
    assert rows(table) == [["dof", "x"], ["1", "1.0", "2.0"], ["2", "3.0", "4.0"]]


def test_long_array(shown):
    a = np.arange(101.0).reshape(-1, 1)
    cfu.disp_array(a[:100], ["a"], ".1f", "plain")
    cfu.disp_array(a, ["a"], ".1f", "plain", number="dof")
    cfu.disp_array(a, ["a"], ".1f", "plain", max_rows=None)
    all_100, short, all_101 = [rows(text) for text, _ in shown]
    assert (len(all_100), len(all_101)) == (101, 102)
    assert short[:2] == [["dof", "a"], ["1", "0.0"]]
    assert short[25:28] == [["25", "24.0"], ["...", "..."], ["77", "76.0"]]
    assert short[51] == ["101", "100.0"]
    assert " ".join(short[52]).startswith("The first 25 and last 25 of 101 rows")
    assert "The first 25" in shown[1][1] and shown[1][1].count("<tr>") == 52


@pytest.mark.parametrize("headers, expected", [([], []), (["a"], [["a"]])])
def test_long_array_with_index_and_integers(headers, expected):
    table = cfu.str_disp_array(np.arange(9).reshape(-1, 1), headers, tablefmt="plain",
                               showindex=True, max_rows=2)
    assert rows(table)[:-1] == expected + [["0", "0"], ["...", "..."], ["8", "8"]]


@pytest.mark.parametrize("a, message", [(np.zeros(3), "a must have"), (3.0, "a must have"),
                                        (lil_matrix((3, 3)), "a is a sparse")])
def test_array_input(a, message):
    with pytest.raises(ValueError, match=message):
        cfu.disp_array(a)


# ------------------------------------------------------- disp_mesh

def test_solid(shown):
    coords, edof, dofs, bdofs, markers = cfst.box_mesh([0, 1, 2], [0, 1], [0, 0.5],
                                                       dofs_per_node=3)
    cfu.disp_mesh(coords.tolist(), edof.tolist(), dofs.tolist(), {"<a>": [1, 2, 3, 4]}, markers)
    text, html = shown[0]
    lines = [line.split(None, 1) for line in text.split("\n")]
    assert lines[:5] == [["nodes", "12 nodes with 3 dofs, 36 dofs in all"],
                         ["elements", "2 hexahedra with 8 nodes"], ["x", "0 to 2"],
                         ["y", "0 to 1"], ["z", "0 to 0.5"]]
    assert "boundary <a>  2 nodes" in text and "boundary &lt;a&gt;" in html


def test_mesh_from_gmsh(shown):
    g = cfg.Geometry()
    for point in [[0, 0], [2, 0], [2, 1], [0, 1]]:
        g.point(point)
    for i in range(4):
        g.line([i, (i + 1) % 4], marker=10 + i)
    g.surface([0, 1, 2, 3], marker=5)
    mesh = cfm.GmshMesh(g, el_type=2, el_size_factor=0.5, dofs_per_node=2)
    arrays = mesh.create()
    cfu.disp_mesh(*arrays)
    text = shown[0][0]
    assert "%d triangles with 3 nodes" % len(arrays[1]) in text
    assert "boundary 12" in text and "region 5" in text
    assert repr(mesh) == ("GmshMesh of geometry with 4 points, 4 curves and 1 surface, with "
                          "el_type=2, el_size_factor=0.5 and dofs_per_node=2")


@pytest.mark.parametrize("index, value, message", [
    (0, [], "coords must"), (1, [1, 2, 3, 4], "edof must"), (1, [[1, 2, 3]], "edof has 3 dofs"),
    (2, [[1, 2]], "dofs must"), (4, [1, 1], "element_markers must")])
def test_mesh_input(index, value, message):
    arrays = list(cfst.rect_mesh([0, 1], [0, 1], dofs_per_node=2))
    arrays[index] = value
    with pytest.raises(ValueError, match=message):
        cfu.disp_mesh(*arrays)


def test_text_for_geometry():
    g = cfg.Geometry()
    assert repr(g) == "Geometry without points"
    g.point([0, 0])
    assert repr(g) == "Geometry with 1 point"
    g.point([1, 0])
    g.line([0, 1])
    assert repr(g) == "Geometry with 2 points and 1 curve"
    assert repr(cfm.GmshMesh("part.geo")).startswith("GmshMesh of 'part.geo', with el_type=2")


# ------------------------------------------------------- draw_matrix

def test_draw_matrix():
    plt.close("all")
    A = csr_matrix(([1.0, 0.0, 2.0], ([0, 1, 2], [0, 1, 1])), shape=(3, 3))   # a stored zero
    cfv.figure()
    cfv.draw_matrix(A)
    ax = plt.gca()
    assert ax.collections[0].get_offsets().tolist() == [[1, 1], [2, 3]]
    assert ax.get_xlim() == (0.5, 3.5) and ax.get_ylim() == (3.5, 0.5)
    plt.close("all")


def test_draw_matrix_with_marked_dofs():
    plt.close("all")
    cfv.figure()
    cfv.draw_matrix(np.ones((3, 3)), mark=[1, 3])
    colors = plt.gca().collections[0].get_facecolors()
    blue = [(x, y) for (x, y), color in zip(plt.gca().collections[0].get_offsets().tolist(), colors)
            if matplotlib.colors.to_hex(color) == "#257de0"]
    assert sorted(blue) == [(1, 1), (1, 3), (3, 1), (3, 3)] and len(colors) == 9
    plt.close("all")


@pytest.mark.parametrize("n", [3, 150])
def test_draw_matrix_with_marked_dofs_in_plotly(n):
    pytest.importorskip("plotly")
    import calfem.vis_plotly as cfv_plotly

    A = lil_matrix((n, n))
    A[0, 0], A[0, 2], A[1, 2] = 1.0, 2.0, 3.0
    cfv_plotly.figure()
    trace = cfv_plotly.draw_matrix(A, mark=[1, 3]).data[0]
    if n == 3:
        np.testing.assert_array_equal(np.array(trace.z, float),
                                      [[1, np.nan, 1], [np.nan, np.nan, 0], [np.nan]*3])
        assert (trace.zmin, trace.zmax) == (0, 1)
    else:
        assert list(trace.marker.color) == ["#257de0", "#257de0", "#b9c4d1"]
    cfv_plotly.close_all()


@pytest.mark.parametrize("mark", [[0], [1, 4]])
def test_marked_dofs_that_do_not_exist(mark):
    with pytest.raises(ValueError, match="mark has dof %d" % mark[-1]):
        cfv.draw_matrix(np.eye(3), mark=mark)


def test_large_matrix_is_seen():
    """Small squares are not lost when the figure is drawn."""
    plt.close("all")
    fig = cfv.figure()
    cfv.draw_matrix(csr_matrix((3000, 3000)) + csr_matrix(np.eye(3000)))
    fig.canvas.draw()
    pixels = np.asarray(fig.canvas.buffer_rgba()).astype(int)
    assert (pixels[..., 2] - pixels[..., 0] > 60).sum() > 200
    plt.close("all")


@pytest.mark.parametrize("n", [3, 150])
def test_draw_matrix_with_plotly(n):
    pytest.importorskip("plotly")
    import calfem.vis_plotly as cfv_plotly

    A = lil_matrix((n, n))
    A[0, 0], A[2, 1] = 1.0, 2.0
    cfv_plotly.figure()
    trace = cfv_plotly.draw_matrix(A).data[0]
    if n == 3:
        z = np.array(trace.z, float)
        assert np.argwhere(z == 1).tolist() == [[0, 0], [2, 1]]
        assert np.array(trace.customdata)[2, 1] == 2
    else:
        assert list(zip(trace.x, trace.y, trace.customdata)) == [(1, 1, 1), (2, 3, 2)]
    cfv_plotly.close_all()


def test_draw_matrix_input():
    for matrix in [np.zeros((2, 3)), [1, 2], np.zeros((0, 0))]:
        with pytest.raises(ValueError, match="K must be a square"):
            cfv.draw_matrix(matrix)
