# -*- coding: utf-8 -*-
"""
Tests for the plots of node, dof and element numbers and of markers in calfem.vis_mpl.

The numbers, their positions and the colors are read from the figure.
"""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import PathCollection, PolyCollection
from matplotlib.colors import to_hex

import calfem.core as cfc
import calfem.structured as cfst
import calfem.vis_mpl as cfv


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def texts():
    """The texts in the figure and the points they belong to."""
    return {t.get_text(): tuple(np.round(t.xy, 6)) for t in plt.gca().texts}


def dots():
    """The scatter dots, as {color: {point: size}}, in the order they are drawn."""
    result = {}
    collections = [c for c in plt.gca().collections if isinstance(c, PathCollection)]
    for c in sorted(collections, key=lambda c: c.get_zorder()):
        sizes = np.broadcast_to(c.get_sizes(), len(c.get_offsets()))
        result[to_hex(c.get_facecolor()[0])] = {
            tuple(point): size for point, size in zip(np.asarray(c.get_offsets()), sizes)}
    return result


@pytest.mark.parametrize("el_type", [2, 3, 16])
@pytest.mark.parametrize("dofs_per_node", [1, 2, 3])
def test_numbers(el_type, dofs_per_node):
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 3], [0, 1, 2], el_type, dofs_per_node)
    ex, ey = cfc.coordxtr(edof, coords, dofs)

    cfv.figure()
    cfv.draw_mesh(coords, edof, dofs_per_node, el_type)
    cfv.draw_node_numbers(coords)
    assert texts() == {str(i + 1): tuple(point) for i, point in enumerate(coords)}

    cfv.figure()
    cfv.draw_dof_numbers(coords, dofs)
    assert texts() == {", ".join(map(str, row)): tuple(point)
                       for row, point in zip(dofs, coords)}

    cfv.figure()
    cfv.draw_element_numbers(ex, ey)
    assert texts() == {str(i + 1): tuple(np.round((ex[i].mean(), ey[i].mean()), 6))
                       for i in range(len(ex))}


def test_chosen_numbers():
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1])
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    cfv.draw_node_numbers(coords, nodes=bdofs["left"])
    assert texts() == {"1": (0, 0), "4": (0, 1)}
    cfv.figure()
    cfv.draw_dof_numbers(coords, dofs, nodes=6)
    assert texts() == {"6": (2, 1)}
    cfv.figure()
    cfv.draw_element_numbers(ex, ey, elements=[2])
    assert texts() == {"2": (1.5, 0.5)}
    cfv.figure()
    cfv.draw_node_numbers(coords, nodes=[])
    assert texts() == {}


def test_lists_and_one_dof_as_a_flat_list():
    cfv.draw_dof_numbers([[0, 0], [1, 0]], [1, 2])
    assert texts() == {"1": (0, 0), "2": (1, 0)}
    cfv.figure()
    cfv.draw_element_numbers([0, 1, 0], [0, 0, 3])
    assert texts() == {"1": (round(1/3, 6), 1)}


def test_crossing_bars_have_their_numbers_apart():
    cfv.draw_element_numbers([[0, 2], [0, 2]], [[0, 2], [2, 0]])
    assert texts() == {"1": (0.8, 0.8), "2": (0.8, 1.2)}


def test_numbers_outside_the_axes_are_hidden():
    coords = cfst.rect_mesh([0, 1, 2], [0, 1])[0]
    cfv.draw_node_numbers(coords)
    plt.xlim(-0.5, 1.5)
    renderer = plt.gcf().canvas.get_renderer()
    plt.gcf().canvas.draw()
    visible = [t.get_text() for t in plt.gca().texts if t._check_xy(renderer)]
    assert visible == ["1", "2", "4", "5"]


@pytest.mark.parametrize("dofs_per_node", [1, 2])
def test_boundary_markers(dofs_per_node):
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1, 2],
                                                  dofs_per_node=dofs_per_node)
    cfv.draw_boundary_markers(bdofs, coords, dofs)
    left, right, bottom, top = dots().values()

    assert set(left) == {(0, 0), (0, 1), (0, 2)}
    assert set(right) == {(2, 0), (2, 1), (2, 2)}
    assert set(bottom) == {(0, 0), (1, 0), (2, 0)}
    assert set(top) == {(0, 2), (1, 2), (2, 2)}

    # Both colors are seen in a corner: the dot below is larger
    assert left[(0, 0)] > bottom[(0, 0)] == bottom[(1, 0)] == left[(0, 1)]

    # The labels are on the boundaries, between two nodes
    labels = texts()
    assert list(labels) == ["left", "right", "bottom", "top"]
    assert labels["left"][0] == 0 and labels["left"][1] in (0.5, 1.5)
    assert labels["top"][1] == 2 and labels["top"][0] in (0.5, 1.5)


def test_boundary_with_number_markers():
    coords = np.array([[0, 0], [1, 0], [0, 1], [1, 1]])
    dofs = [[1], [2], [3], [4]]
    bdofs = {0: [1, 2], 10: [1, 3], 20: [4], 30: []}
    cfv.draw_boundary_markers(bdofs, coords, dofs)
    assert texts() == {"10": (0, 0.5), "20": (1, 1)}
    cfv.figure()
    cfv.draw_boundary_markers(bdofs, coords, dofs, markers=0)
    assert texts() == {"0": (0.5, 0)}


@pytest.mark.parametrize("nodes, corners", [(2, 2), (3, 3), (4, 4), (6, 3), (8, 4)])
def test_element_markers(nodes, corners):
    ex = np.array([[0, 1, 1, 0, 0.5, 1, 0.5, 0][:nodes]])
    ey = np.array([[0, 0, 1, 1, 0, 0.5, 1, 0.5][:nodes]])
    ex = np.vstack((ex, ex + 1, ex + 2))
    ey = np.vstack((ey, ey, ey))
    cfv.draw_element_markers(ex, ey, [7, 5, 7])
    five, seven = [c for c in plt.gca().collections if isinstance(c, PolyCollection)]
    assert len(five.get_paths()) == 1 and len(seven.get_paths()) == 2
    np.testing.assert_array_equal(five.get_paths()[0].vertices[:corners, 0], ex[1, :corners])
    assert to_hex(five.get_facecolor()[0]) != to_hex(seven.get_facecolor()[0])
    assert set(texts()) == {"5", "7"}


def test_errors():
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2], [0, 1])
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    solid = cfst.box_mesh([0, 1], [0, 1], [0, 1])

    for function, arguments, message in [
        (cfv.draw_node_numbers, (solid[0],), "coords must have"),
        (cfv.draw_dof_numbers, (solid[0], solid[2]), "coords must have"),
        (cfv.draw_boundary_markers, (solid[3], solid[0], solid[2]), "coords must have"),
        (cfv.draw_node_numbers, (coords, [0]), "nodes must be integers from 1 to 6"),
        (cfv.draw_node_numbers, (coords, [7]), "nodes must be integers from 1 to 6"),
        (cfv.draw_node_numbers, (coords, [1.0]), "nodes must be integers from 1 to 6"),
        (cfv.draw_element_numbers, (ex, ey, [3]), "elements must be integers from 1 to 2"),
        (cfv.draw_dof_numbers, (coords, dofs[:4]), "dofs must have one row"),
        (cfv.draw_element_numbers, (ex, ey[:1]), "ex and ey must have the same shape"),
        (cfv.draw_boundary_markers, (bdofs, coords, dofs, ["inside"]), "markers has 'inside'"),
        (cfv.draw_element_markers, (ex, ey, [1]), "element_markers must have one"),
    ]:
        with pytest.raises(ValueError, match=message):
            function(*arguments)


def test_too_many_numbers():
    coords = np.zeros((2001, 2))
    with pytest.raises(ValueError, match="2001 numbers are too many.*Use nodes"):
        cfv.draw_node_numbers(coords)
    cfv.draw_node_numbers(coords, nodes=[2001])
    assert list(texts()) == ["2001"]


def test_code_in_the_mesh_guide(monkeypatch):
    page = (root_dir / "docs/docs/mesh_guide.md").read_text(encoding="utf-8")
    wall = page[page.index("## What is a mesh?"):page.index("## Check the mesh in a figure")]
    section = page[page.index("## Check the mesh in a figure"):
                   page.index("## Rectangles and boxes")]
    arrays = re.findall(r"``` Python\n(.*?)```", wall, re.DOTALL)[0]
    figure, left = re.findall(r"``` Python\n(.*?)```", section, re.DOTALL)

    monkeypatch.setattr(cfv, "show_and_wait", lambda: None)
    variables = {"cfc": cfc}
    exec(arrays, variables)
    exec(figure, variables)
    shown = [t.get_text() for t in plt.gca().texts]
    # Nodes, dofs, elements, regions and boundaries
    assert shown == list("123456") + list("123456") + ["1", "2"] + ["1", "2"] + ["10", "20"]

    cfv.figure()
    exec(left, variables)
    assert texts() == {"1": (0, 0), "4": (0, 1)}
