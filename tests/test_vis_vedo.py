# -*- coding: utf-8 -*-
"""
Tests of calfem.vis_vedo.

The tests look at the coordinates and values of the objects that are drawn, and do not
open a window.
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("vedo")

import vtk

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import calfem.structured as cfst
import calfem.vis_vedo as cfv

FLOW, SOLID, PLATE = 3, 4, 6


@pytest.fixture(autouse=True)
def empty_window():
    """Start each test without figures."""
    cfv.VedoPlotWindow.instance().plot_window = cfv.VedoMainWindow()


def drawn():
    """The objects in the current figure."""
    window = cfv.VedoPlotWindow.instance().plot_window
    return window.meshes[window.fig]


def box(dofs_per_node):
    """A box of 3 x 2 x 1 elements, with the nodes numbered in random order."""
    coords, edof, dofs, _, _ = cfst.box_mesh([0, 1, 2, 3], [0, 1, 2], [0, 1], dofs_per_node)
    order = np.random.default_rng(0).permutation(len(coords))
    nodes = np.argsort(order)[(edof[:, ::dofs_per_node] - 1)//dofs_per_node]
    return coords[order], dofs[nodes].reshape(len(edof), -1), dofs, nodes


def field(points):
    """A value that is different in every node of the box."""
    return points[:, 0] + 10*points[:, 1] + 100*points[:, 2]


# ---- draw_displaced_mesh ----


@pytest.mark.parametrize("element_type, dofs_per_node", [(FLOW, 1), (SOLID, 3)])
def test_nodal_values_are_drawn_at_their_nodes(element_type, dofs_per_node):
    coords, edof, dofs, nodes = box(dofs_per_node)
    values = field(coords)

    for scalars in (values, values.reshape(-1, 1), values[nodes]):
        mesh = cfv.draw_displaced_mesh(edof, coords, dofs, element_type, scalars=scalars,
                                       scalar_title="T")
        np.testing.assert_allclose(mesh.pointdata["T"], field(mesh.vertices), rtol=1e-5)


@pytest.mark.parametrize("shape", [(-1,), (-1, 1)])
def test_element_values_are_drawn_in_their_elements(shape):
    coords, edof, dofs, nodes = box(3)
    centers = coords[nodes].mean(axis=1)
    values = np.arange(len(edof), dtype=float)

    mesh = cfv.draw_displaced_mesh(edof, coords, dofs, SOLID, scalars=values.reshape(shape),
                                   scalar_title="s")

    drawn_values = np.asarray(mesh.celldata["s"], dtype=int)
    assert set(drawn_values) == set(range(len(edof)))
    for face, element in zip(mesh.cells, drawn_values):
        distance = np.asarray(mesh.vertices)[list(face)].mean(axis=0) - centers[element]
        np.testing.assert_allclose(np.linalg.norm(distance), 0.5, atol=1e-5)


def test_displaced_solid():
    coords, edof, dofs, _ = box(3)
    a = 0.001*np.arange(dofs.size)
    offset = [5, 0, -1]

    mesh = cfv.draw_displaced_mesh(edof, coords, dofs, SOLID, a, def_scale=2, offset=offset)

    expected = coords + 2*a.reshape(-1, 3) + offset
    for point in np.asarray(mesh.vertices):
        assert np.abs(expected - point).sum(axis=1).min() < 1e-5


def test_displaced_plate():
    coords, edof, dofs, _, _ = cfst.rect_mesh([0, 1, 2], [0, 1], dofs_per_node=3)
    a = np.zeros(dofs.size)
    a[::3] = field(np.column_stack((coords, np.zeros(len(coords)))))

    mesh = cfv.draw_displaced_mesh(edof, coords, dofs, PLATE, a, [1.0, 2.0], offset=[0, 0, 3])

    points = np.asarray(mesh.vertices)
    np.testing.assert_allclose(points[:, 2], points[:, 0] + 10*points[:, 1] + 3, rtol=1e-5)


def test_render_nodes_of_displaced_solid():
    coords, edof, dofs, _ = box(3)
    cfv.draw_displaced_mesh(edof, coords, dofs, SOLID, render_nodes=True)
    window = cfv.VedoPlotWindow.instance().plot_window
    assert len(window.meshes[0]) == 1
    assert len(window.nodes[0]) == len(coords)


# ---- Springs, bars and beams ----

LINE_COORDS = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
LINE_ELEMENTS = {
    "spring": (1, [[1, 2], [2, 3]], np.arange(1, 4).reshape(3, 1)),
    "bar": (2, [np.r_[1:7], np.r_[4:10]], np.arange(1, 10).reshape(3, 3)),
    "beam": (5, [np.r_[1:13], np.r_[7:19]], np.arange(1, 19).reshape(3, 6)),
}


@pytest.mark.parametrize("name", LINE_ELEMENTS)
def test_line_elements(name):
    element_type, edof, dofs = LINE_ELEMENTS[name]
    a = np.full((dofs.size, 1), 0.1)

    assert len(cfv.draw_mesh(edof, LINE_COORDS, dofs, element_type)) == 2

    values = np.arange(4.0 if name == "beam" else 2.0)
    for scalars in (values, values.reshape(-1, 1)):
        elements = cfv.draw_displaced_mesh(edof, LINE_COORDS, dofs, element_type, a, scalars,
                                           scalar_title="N", render_nodes=True)
        assert len(elements) == 2
        data = elements[1].pointdata if name == "beam" else elements[1].celldata
        assert set(np.ravel(data["N"])) == ({2.0, 3.0} if name == "beam" else {1.0})


# ---- Vectors ----


def test_flux_with_negative_components():
    ex, ey, ez = np.zeros((2, 8)), np.zeros((2, 8)), np.zeros((2, 8))
    ex[1] = 5
    cfv.elflux(ex, ey, ez, np.array([[-4.0, 0, 0], [-2, 0, 0]]), scale=2)

    window = cfv.VedoPlotWindow.instance().plot_window
    lengths = [np.ptp(np.asarray(arrow.vertices)[:, 0]) for arrow in window.vectors[0]]
    np.testing.assert_allclose(lengths, [2, 1], rtol=1e-3)


def test_principal_stresses_in_compression():
    ex, ey, ez = np.zeros((1, 8)), np.zeros((1, 8)), np.zeros((1, 8))
    cfv.elprinc(ex, ey, ez, np.array([[-1.0, -2, -4]]), np.eye(3).reshape(1, 3, 3), scale=2)

    window = cfv.VedoPlotWindow.instance().plot_window
    lengths = [np.ptp(np.asarray(arrow.vertices), axis=0).max() for arrow in window.vectors[0]]
    np.testing.assert_allclose(lengths, [0.5, 1, 2], rtol=1e-3)


# ---- Input ----


@pytest.mark.parametrize("draw", [cfv.draw_mesh, cfv.draw_displaced_mesh])
@pytest.mark.parametrize("kind", ["spring", "solid"])
def test_offset_does_not_change_the_coordinates(draw, kind):
    if kind == "spring":
        element_type, edof, dofs = LINE_ELEMENTS["spring"]
        coords = np.array(LINE_COORDS)              # Integers
    else:
        coords, edof, dofs, _ = box(3)
        element_type = SOLID
    before = coords.copy()

    objects = draw(edof, coords, dofs, element_type, offset=[10.5, 0, 0])

    np.testing.assert_array_equal(coords, before)
    if not isinstance(objects, list):
        objects = [objects]
    left = min(np.asarray(o.vertices)[:, 0].min() for o in objects)
    assert left == pytest.approx(10.5, abs=0.05)


def test_wrong_number_of_values():
    coords, edof, dofs, _ = box(3)
    with pytest.raises(ValueError, match="scalar"):
        cfv.draw_displaced_mesh(edof, coords, dofs, SOLID, scalars=np.ones(5))


# ---- Figures and animation ----


def test_animation_without_figure():
    coords, edof, dofs, _ = box(3)
    cfv.animation(edof, coords, dofs, SOLID, np.ones(dofs.size), steps=2)

    window = cfv.VedoPlotWindow.instance().plot_window
    keyframes = window.keyframes[0][0]
    assert window.mode_anim[0]
    assert sorted(keyframes) == [0.0, 0.5, 1.0]
    np.testing.assert_allclose(np.asarray(keyframes[1.0].vertices),
                               np.asarray(keyframes[0.0].vertices) + 1, atol=1e-5)


def test_figures_have_their_own_objects_and_background():
    coords, edof, dofs, _ = box(3)
    cfv.figure(1, bg="black")
    cfv.draw_mesh(edof, coords, dofs, SOLID, render_nodes=False)
    cfv.figure(3, flat=True)
    cfv.draw_displaced_mesh(edof, coords, dofs, SOLID)
    cfv.figure(1, bg="black")

    window = cfv.VedoPlotWindow.instance().plot_window
    assert [len(m) for m in window.meshes] == [6, 0, 1]
    assert window.bg == ["black", "white", "white"]
    assert window.mode_2D == [False, False, True]


def test_export_creates_the_folder(tmp_path):
    coords, edof, dofs, _ = box(3)
    mesh = cfv.draw_displaced_mesh(edof, coords, dofs, SOLID)
    cfv.export_vtk(str(tmp_path / "new" / "box"), mesh)
    assert (tmp_path / "new" / "box.vtk").stat().st_size > 0


DRAW_FIGURES = """
import numpy as np
import calfem.structured as cfst
import calfem.vis_vedo as cfv

coords, edof, dofs, bdofs, _ = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1], dofs_per_node=3)
a = 0.01*np.arange(dofs.size)

cfv.figure(1, bg="black")
cfv.draw_mesh(edof, coords, dofs, 4)
cfv.figure(2)
cfv.draw_displaced_mesh(edof, coords, dofs, 4, a, [1, 2])
cfv.add_scalar_bar("Stress")
cfv.figure(3)
cfv.animation(edof, coords, dofs, 4, a, steps=2)
cfv.figure(1, bg="black")
cfv.show_and_wait()

window = cfv.VedoPlotWindow.instance().plot_window
print("figures:", window.rendered)
"""


@pytest.mark.skipif(vtk.vtkVersion().GetVTKMajorVersion()*100
                    + vtk.vtkVersion().GetVTKMinorVersion() < 904,
                    reason="VTK before 9.4 needs a display")
def test_draw_figures_without_a_window():
    """In a process of its own, since VTK can end the process if it can not draw."""
    env = dict(os.environ, CFV_NO_BLOCK="YES",
               PYTHONPATH=str(Path(__file__).parent.parent / "src"))
    result = subprocess.run([sys.executable, "-c", DRAW_FIGURES], env=env, timeout=120,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "figures: 3" in result.stdout
