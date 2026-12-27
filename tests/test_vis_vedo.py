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


DRAW_WITH_VTK = """
import vtk
window = vtk.vtkRenderWindow()
window.SetOffScreenRendering(1)
window.AddRenderer(vtk.vtkRenderer())
window.Render()
print("OpenGL", window.SupportsOpenGL())
"""


@pytest.fixture(scope="module")
def can_draw():
    """
    Skip the test if VTK can not draw on this computer, for example without OpenGL.

    VTK is used without CALFEM, so that errors in CALFEM are not skipped.
    """
    result = subprocess.run([sys.executable, "-c", DRAW_WITH_VTK], timeout=120,
                            capture_output=True, text=True)
    if result.returncode != 0 or "OpenGL 1" not in result.stdout:
        pytest.skip("VTK can not draw on this computer")


def test_draw_figures_without_a_window(can_draw):
    """In a process of its own, since VTK can end the process if it can not draw."""
    env = dict(os.environ, CFV_NO_BLOCK="YES",
               PYTHONPATH=str(Path(__file__).parent.parent / "src"))
    result = subprocess.run([sys.executable, "-c", DRAW_FIGURES], env=env, timeout=120,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert "figures: 3" in result.stdout


def test_example_with_a_solid(can_draw):
    root = Path(__file__).parent.parent
    env = dict(os.environ, CFV_NO_BLOCK="YES", PYTHONPATH=str(root / "src"))
    result = subprocess.run([sys.executable, str(root / "examples" / "exv6.py")], env=env,
                            timeout=120, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    flow_in, flow_out = [float(line.split()[-1]) for line in result.stdout.splitlines()
                         if line.startswith("Heat flow")]
    assert flow_in == pytest.approx(flow_out, abs=1)
    assert flow_in == pytest.approx(887, rel=0.02)


# ---- Functions for solids ----

TETRA, HEXA = 4, 5


def tetra_box(dofs_per_node=1):
    """The box, with 6 tetrahedra in each hexahedron."""
    coords, _, dofs, nodes = box(dofs_per_node)
    corners = [[0, 1, 2, 6], [0, 2, 3, 6], [0, 3, 7, 6], [0, 7, 4, 6], [0, 4, 5, 6],
               [0, 5, 1, 6]]
    nodes = nodes[:, corners].reshape(-1, 4)
    return coords, dofs[nodes].reshape(len(nodes), -1), dofs, nodes


def solid(el_type, dofs_per_node=1):
    return (tetra_box if el_type == TETRA else box)(dofs_per_node)


def window():
    return cfv.VedoPlotWindow.instance().plot_window


def area(mesh):
    """The area, from triangles, since the faces of hexahedra have four corners."""
    vertices = np.asarray(mesh.vertices, dtype=float)
    total = 0
    for face in mesh.cells:
        p = vertices[list(face)]
        for i in range(1, len(p) - 1):
            total += np.linalg.norm(np.cross(p[i] - p[0], p[i + 1] - p[0]))/2
    return total


def label_texts():
    """The texts of all numbers and markers in the current figure."""
    texts = []
    for actor in drawn():
        if isinstance(actor, vtk.vtkActor2D):
            strings = actor.GetMapper().GetInput().GetPointData().GetAbstractArray("labels")
            texts += [strings.GetValue(i) for i in range(strings.GetNumberOfValues())]
    return texts


@pytest.mark.parametrize("dofs_per_node", [1, 3])
@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_draw_mesh_draws_the_outside(el_type, dofs_per_node):
    coords, edof, _, _ = solid(el_type, dofs_per_node)
    mesh = cfv.draw_mesh(coords.tolist(), edof.tolist(), dofs_per_node, el_type, title="Box",
                         show_nodes=True)
    assert area(mesh) == pytest.approx(22)
    if el_type == HEXA:
        assert mesh.ncells == 22
    assert len(drawn()) == 2
    assert len(window().msg[0]) == 1


def test_draw_mesh_accepts_both_orders():
    coords, edof, dofs, _ = box(3)
    new = [cfv.draw_mesh(coords, edof, 3, HEXA),
           cfv.draw_mesh(coords=coords, edof=edof, dofs_per_node=3, el_type=HEXA)]
    old = [cfv.draw_mesh(edof, coords, dofs, SOLID, 0.01, alpha=0.5),
           cfv.draw_mesh(edof, coords, dof=dofs, element_type=SOLID),
           cfv.draw_mesh(edof=edof, coord=coords, dof=dofs, element_type=SOLID, color="red")]
    assert [m.ncells for m in new] == [22, 22]
    assert [len(m) for m in old] == [6, 6, 6]

    with pytest.raises(TypeError, match="scale"):
        cfv.draw_mesh(coords, edof, 3, HEXA, scale=2)
    with pytest.raises(TypeError, match="needs"):
        cfv.draw_mesh(coords, edof, 3)
    with pytest.raises(TypeError, match="needs"):
        cfv.draw_mesh(edof, coords, dofs)


@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_draw_nodal_values(el_type):
    coords, edof, _, _ = solid(el_type)
    mesh = cfv.draw_nodal_values(field(coords), coords, edof, 1, el_type)
    np.testing.assert_allclose(mesh.pointdata["values"], field(mesh.vertices), rtol=1e-5)


@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_draw_element_values(el_type):
    coords, edof, _, nodes = solid(el_type)
    mesh = cfv.draw_element_values(np.arange(len(edof)), coords, edof, 1, el_type)

    # All corners of a face are nodes of the element that the value belongs to
    vertices = np.asarray(mesh.vertices)
    for face, element in zip(mesh.cells, np.asarray(mesh.celldata["values"], dtype=int)):
        for point in vertices[list(face)]:
            assert np.abs(coords[nodes[element]] - point).sum(axis=1).min() < 1e-6


def test_displacements():
    coords, edof, dofs, _ = box(3)
    u = np.column_stack((0*coords[:, 0], 0*coords[:, 0], 0.01*coords[:, 0]))

    # The largest displacement is 0.1 times the length 3
    for a in (u, u.reshape(-1, 1)):
        mesh = cfv.draw_displacements(a, coords, edof, 3, HEXA, draw_undisplaced_mesh=True)
        assert mesh.vertices[:, 2].max() == pytest.approx(1.3)

    mesh = cfv.draw_displacements(u, coords, edof, 3, HEXA, magnfac=100)
    assert mesh.vertices[:, 2].max() == pytest.approx(4)
    mesh = cfv.draw_nodal_values(coords[:, 0], coords, edof, 3, HEXA, displacements=u,
                                 magnfac=100, draw_undisplaced_mesh=True)
    assert mesh.vertices[:, 2].max() == pytest.approx(4)
    assert cfv.draw_displacements(0*u, coords, edof, 3, HEXA).vertices[:, 2].max() == 1


@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_section_with_nodal_values(el_type):
    coords, edof, _, _ = solid(el_type)
    section = cfv.draw_section(field(coords), coords, edof, 1, el_type, [1.25, 0, 0], [2, 0, 0])

    points = np.asarray(section.vertices)
    assert points[:, 0].min() == 0
    assert points[:, 0].max() == pytest.approx(1.25)
    np.testing.assert_allclose(section.pointdata["values"], field(points), rtol=1e-5, atol=1e-5)

    # The part that is left is closed: 1.25 x 2 x 1
    assert area(section) == pytest.approx(2*(1.25*2 + 1.25*1 + 2*1))


def test_section_in_a_plane_that_is_not_parallel_to_the_sides():
    coords, edof, _, _ = solid(TETRA)
    point, normal = np.array([1.5, 1, 0.5]), np.array([1, 1, -0.5])
    section = cfv.draw_section(field(coords), coords, edof, 1, TETRA, point, normal)
    points = np.asarray(section.vertices)
    distance = (points - point) @ normal
    assert distance.max() == pytest.approx(0, abs=1e-5)
    np.testing.assert_allclose(section.pointdata["values"], field(points), rtol=1e-4, atol=1e-4)


def test_section_with_element_values():
    coords, edof, _, nodes = solid(HEXA)
    values = coords[nodes].mean(axis=1)[:, 0]
    section = cfv.draw_section(values, coords, edof, 1, HEXA, [1.5, 0, 0], [1, 0, 0])
    assert set(np.asarray(section.celldata["values"])) == {0.5, 1.5}


@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_isosurfaces(el_type):
    coords, edof, _, _ = solid(el_type)
    x = coords[:, 0]

    surfaces = cfv.draw_isosurfaces(x, coords, edof, 1, el_type, levels=[0.5, 2.25])
    np.testing.assert_allclose(np.unique(np.round(surfaces.vertices[:, 0], 4)), [0.5, 2.25])
    np.testing.assert_allclose(surfaces.pointdata["values"], surfaces.vertices[:, 0], rtol=1e-5)
    assert area(surfaces) == pytest.approx(2*2)

    surfaces = cfv.draw_isosurfaces(x, coords, edof, 1, el_type, levels=3)
    np.testing.assert_allclose(np.unique(np.round(surfaces.vertices[:, 0], 4)), [0.75, 1.5, 2.25])


def test_color_limits_and_one_color_bar():
    coords, edof, _, _ = solid(HEXA)
    x = coords[:, 0]

    # The limits of a section are from the whole solid
    section = cfv.draw_section(x, coords, edof, 1, HEXA, [1, 0, 0], [1, 0, 0])
    assert section.mapper.GetLookupTable().GetRange() == (0, 3)
    surfaces = cfv.draw_isosurfaces(x, coords, edof, 1, HEXA, clim=(-5, 5))
    assert surfaces.mapper.GetLookupTable().GetRange() == (-5, 5)

    assert section.scalarbar is None
    assert surfaces.scalarbar is not None

    cfv.figure(2)
    cfv.draw_nodal_values(x, coords, edof, 1, HEXA)
    assert surfaces.scalarbar is not None

    # The same value in all nodes
    cfv.draw_nodal_values(np.ones(len(coords)), coords, edof, 1, HEXA)


def test_numbers():
    coords, edof, dofs, nodes = solid(HEXA)
    cfv.draw_node_numbers(coords, nodes=[1, 24])
    assert label_texts() == ["1", "24"]

    ex, ey, ez = np.moveaxis(coords[nodes], 2, 0)
    cfv.draw_element_numbers(ex, ey, ez)
    assert label_texts()[2:] == ["1", "2", "3", "4", "5", "6"]
    points = drawn()[-1].GetMapper().GetInput()
    assert points.GetPoint(5) == pytest.approx(coords[nodes[5]].mean(axis=0))

    with pytest.raises(ValueError, match="nodes"):
        cfv.draw_node_numbers(coords, nodes=[25])
    with pytest.raises(ValueError, match="same shape"):
        cfv.draw_element_numbers(ex, ey[:2], ez)
    with pytest.raises(ValueError, match="4 columns"):
        cfv.draw_element_numbers(ex[:, :3], ey[:, :3], ez[:, :3])


def test_boundary_markers():
    coords, edof, dofs, bdofs, _ = cfst.box_mesh([0, 1, 2], [0, 1], [0, 1], dofs_per_node=3)
    cfv.draw_boundary_markers(bdofs, coords, dofs)
    assert sorted(label_texts()) == sorted(bdofs)

    cfv.figure(2)
    cfv.draw_boundary_markers(bdofs, coords, dofs, markers="left")
    assert label_texts() == ["left"]
    np.testing.assert_allclose(np.asarray(drawn()[0].vertices)[:, 0], 0)

    with pytest.raises(ValueError, match="wrong"):
        cfv.draw_boundary_markers(bdofs, coords, dofs, markers=["wrong"])


@pytest.mark.parametrize("el_type", [TETRA, HEXA])
def test_element_markers(el_type):
    coords, _, _, nodes = solid(el_type)
    ex, ey, ez = np.moveaxis(coords[nodes], 2, 0)
    markers = np.where(ex.mean(axis=1) < 1, 7, 3)

    cfv.draw_element_markers(ex, ey, ez, markers)

    assert label_texts() == ["3", "7"]
    areas = [area(m) for m in drawn() if not isinstance(m, vtk.vtkActor2D)]
    np.testing.assert_allclose(areas, [2*(2*2 + 2 + 2), 2*(2 + 2 + 1)], rtol=1e-6)

    with pytest.raises(ValueError, match="one marker for each element"):
        cfv.draw_element_markers(ex, ey, ez, markers[:-1])


def test_errors_for_solids():
    coords, edof, _, _ = solid(HEXA)
    x = coords[:, 0]

    def error(text, function, *args, **kwargs):
        with pytest.raises(ValueError, match=text):
            function(*args, **kwargs)

    error("vis_mpl", cfv.draw_mesh, coords, edof, 1, 3)
    error("coords", cfv.draw_mesh, coords[:, :2], edof, 1, HEXA)
    error("8 columns", cfv.draw_mesh, coords, edof[:, :4], 1, HEXA)
    error("24 columns", cfv.draw_mesh, coords, edof, 3, HEXA)
    error("edof has dofs", cfv.draw_mesh, coords[:-1], edof, 1, HEXA)
    error("each node", cfv.draw_nodal_values, x[:-1], coords, edof, 1, HEXA)
    error("each element", cfv.draw_element_values, x, coords, edof, 1, HEXA)
    error("node or element", cfv.draw_section, x[:-1], coords, edof, 1, HEXA, [1, 0, 0], [1, 0, 0])
    error("not cut", cfv.draw_section, x, coords, edof, 1, HEXA, [9, 0, 0], [1, 0, 0])
    error("zero", cfv.draw_section, x, coords, edof, 1, HEXA, [1, 0, 0], [0, 0, 0])
    error("No level", cfv.draw_isosurfaces, x, coords, edof, 1, HEXA, levels=[-1, 9])
    error("levels", cfv.draw_isosurfaces, x, coords, edof, 1, HEXA, levels=0)
    assert drawn() == []


def test_figure_without_number():
    coords, edof, _, _ = solid(HEXA)
    for i in range(3):
        cfv.figure()
        assert window().fig == i
        cfv.draw_mesh(coords, edof, 1, HEXA)


def test_doctests():
    """The examples in the docstrings, with the output that they show."""
    import doctest
    result = doctest.testmod(cfv)
    assert result.attempted > 40
    assert result.failed == 0
