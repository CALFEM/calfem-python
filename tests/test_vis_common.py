# -*- coding: utf-8 -*-
"""
Compare calfem.vis_mpl and calfem.vis_plotly: a script can be used with both, and the figures
have the same contents.
"""

import inspect
import sys
from pathlib import Path

script_dir = Path(__file__).parent.parent
src_dir = script_dir / "src"
sys.path.insert(0, str(src_dir))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.collections import PolyCollection

go = pytest.importorskip("plotly.graph_objects")

import calfem.core as cfc
import calfem.structured as cfst
import calfem.vis_mpl as cfv_mpl
import calfem.vis_plotly as cfv_plotly

MODULES = [cfv_mpl, cfv_plotly]

# Functions in vis_mpl that belong to Matplotlib, Qt or old scripts
ONLY_MPL = {
    "camera3d", "ce2vf", "create_ordered_polys", "draw_ordered_polys", "error", "figure_class",
    "figure_widget", "gca", "get_color_bar", "info", "ioff", "ion", "pltstyle",
    "point_in_geometry", "set_block_at_show", "set_figure_dpi", "set_mappable",
    "show_and_wait_mpl", "subplot",
}
ONLY_PLOTLY = {"save_figure"}

# Passed on to Matplotlib with all arguments
NOT_COMPARED = {"axis", "title"}

# The width of the arrows is a part of the figure in Matplotlib, and pixels in Plotly. A figure
# in Plotly has the size of the window if no size is given
OTHER_DEFAULTS = {("draw_element_flux", "arrow_width"), ("figure", "fig_size")}


def functions(module):
    return {name: f for name, f in vars(module).items()
            if inspect.isfunction(f) and not name.startswith("_")
            and f.__module__ == module.__name__ and f.__name__ == name}


@pytest.fixture(autouse=True)
def new_figures():
    for cfv in MODULES:
        cfv.close_all()
    yield
    for cfv in MODULES:
        cfv.close_all()


@pytest.fixture
def mesh():
    """Quads with two dofs in each node."""
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh([0, 1, 2, 4], [0, 1, 3], dofs_per_node=2)
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    return coords, edof, dofs, bdofs, ex, ey


@pytest.fixture
def solid():
    return cfst.box_mesh([0, 1, 2, 3], [0, 1, 2, 3], [0, 1, 2, 3])


# ------------------------------------------------------- the functions

def test_same_functions():
    mpl, plotly = functions(cfv_mpl), functions(cfv_plotly)
    assert set(mpl) - set(plotly) == ONLY_MPL
    assert set(plotly) - set(mpl) == ONLY_PLOTLY


@pytest.mark.parametrize("name", sorted(set(functions(cfv_mpl)) - ONLY_MPL - NOT_COMPARED))
def test_same_arguments(name):
    """The same names, order and defaults. More arguments in Plotly are last with a default."""
    mpl = list(inspect.signature(functions(cfv_mpl)[name]).parameters.values())
    plotly = list(inspect.signature(functions(cfv_plotly)[name]).parameters.values())
    assert [p.name for p in plotly[:len(mpl)]] == [p.name for p in mpl]
    for p, q in zip(mpl, plotly):
        if (name, p.name) not in OTHER_DEFAULTS:
            assert p.default == q.default, p.name
    assert all(p.default is not inspect.Parameter.empty for p in plotly[len(mpl):])


# ------------------------------------------------------- the figures

def drawn_points(cfv):
    """The different corners of what is drawn in the current figure."""
    if cfv is cfv_mpl:
        points = [path.vertices for collection in plt.gca().collections
                  if isinstance(collection, PolyCollection) for path in collection.get_paths()]
        points = np.vstack(points)
    else:
        points = np.vstack([np.array([t.x, t.y], float).T for t in cfv.gcf().data
                            if t.mode == "lines"])
        points = points[np.isfinite(points[:, 0])]
    return np.unique(np.round(points, 9), axis=0)


def calls(mesh):
    coords, edof, dofs, bdofs, ex, ey = mesh
    a = 0.01*np.arange(dofs.size)**1.5
    values = np.arange(len(edof))
    return {
        "mesh": lambda cfv: cfv.draw_mesh(coords, edof, 2, 3),
        "elements": lambda cfv: cfv.draw_elements(ex, ey),
        "displacements": lambda cfv: cfv.draw_displacements(a, coords, edof, 2, 3),
        "displacements with undisplaced": lambda cfv: cfv.draw_displacements(
            a, coords, edof, 2, 3, draw_undisplaced_mesh=True, magnfac=0.5),
        "values": lambda cfv: cfv.draw_element_values(values, coords, edof, 2, 3, a, magnfac=3),
        "elval2": lambda cfv: cfv.elval2(ex, ey, values),
        "regions": lambda cfv: cfv.draw_element_markers(ex, ey, values % 2),
    }


@pytest.mark.parametrize("name", list(calls([None, np.zeros((1, 1)), np.zeros(1)] + 3*[None])))
def test_same_figure(mesh, name):
    draw = calls(mesh)[name]
    for cfv in MODULES:
        cfv.figure()
        draw(cfv)
    np.testing.assert_allclose(drawn_points(cfv_mpl), drawn_points(cfv_plotly))


@pytest.mark.parametrize("n_nodes, el_type", [(2, 1), (3, 2), (4, 3), (6, 9), (8, 16)])
def test_same_element_types(n_nodes, el_type):
    coords = np.array([[0, 0], [2, 0], [2, 2], [0, 2], [1, 0], [2, 1], [1, 2], [0, 1]], float)
    edof = np.arange(1, n_nodes + 1).reshape(1, -1)
    for cfv in MODULES:
        cfv.figure()
        cfv.draw_mesh(coords, edof, 1, el_type)
    np.testing.assert_allclose(drawn_points(cfv_mpl), drawn_points(cfv_plotly))
    corners = {9: 3, 16: 4}.get(el_type, n_nodes)
    assert len(drawn_points(cfv_mpl)) == corners


@pytest.mark.parametrize("cfv", MODULES)
def test_lists(cfv, mesh):
    coords, edof, dofs, bdofs, ex, ey = [m if isinstance(m, dict) else m.tolist() for m in mesh]
    values, nodal = list(range(len(edof))), list(range(len(coords)))
    cfv.draw_mesh(coords, edof, 2, 3, filled=True, show_nodes=True)
    cfv.draw_elements(ex, ey, show_nodes=True)
    cfv.draw_elements(ex[0], ey[0])
    cfv.draw_node_circles(ex, ey)
    cfv.draw_element_values(values, coords, edof, 2, 3)
    cfv.draw_element_values([[v] for v in values], coords, edof, 2, 3)
    cfv.draw_displacements(list(range(2*len(coords))), coords, edof, 2, 3)
    cfv.draw_element_flux([[1, 2]]*len(edof), coords, edof, 2, 3)
    for draw in (cfv.draw_nodal_values, cfv.draw_nodal_values_contourf,
                 cfv.draw_nodal_values_contour, cfv.draw_nodal_values_shaded):
        draw(nodal, coords, edof, dofs_per_node=2)
    cfv.draw_node_numbers(coords)
    cfv.draw_dof_numbers(coords, dofs)
    cfv.draw_element_numbers(ex, ey)
    cfv.draw_boundary_markers(bdofs, coords, dofs)
    cfv.draw_element_markers(ex, ey, values)


def test_nodal_values_of_elements_with_nodes_on_the_sides():
    coords = np.array([[0, 0], [2, 0], [0, 2], [1, 0], [1, 1], [0, 1]], float)
    edof = [[1, 2, 3, 4, 5, 6]]
    values = coords[:, 0]**2
    cfv_mpl.figure()
    drawn = cfv_mpl.draw_nodal_values(values, coords, edof)
    np.testing.assert_allclose(np.ravel(drawn.get_array()), values)
    cfv_plotly.draw_nodal_values(values, coords, edof, resolution=5)
    z = np.array(cfv_plotly.gcf().data[0].z, float)
    # Linear between the nodes. The last point is in the corner, where round-off decides
    np.testing.assert_allclose(z[0][:4], [0, 0.5, 1, 2.5], atol=1e-6)


# ------------------------------------------------------- colors

def color_range(cfv):
    if cfv is cfv_mpl:
        return tuple(plt.gca().collections[0].get_clim()
                     if plt.gci() is None else plt.gci().get_clim())
    for trace in cfv.gcf().data:
        if trace.type in ("heatmap", "contour"):
            return trace.zmin, trace.zmax
        if trace.marker.showscale:
            return trace.marker.cmin, trace.marker.cmax


@pytest.mark.parametrize("cfv", MODULES)
@pytest.mark.parametrize("name", ["draw_element_values", "draw_nodal_values",
                                  "draw_nodal_values_contourf", "draw_nodal_values_contour",
                                  "draw_nodal_values_shaded", "draw_element_flux"])
def test_color_arguments(cfv, name, mesh, monkeypatch):
    coords, edof = mesh[:2]
    values, more = coords[:, 0], {}
    if name == "draw_element_values":
        values = np.arange(len(edof))
    if name == "draw_element_flux":
        values, more = np.ones((len(edof), 2)), dict(color_by_magnitude=True)

    drawn = []
    set_mappable = cfv_mpl.set_mappable
    monkeypatch.setattr(cfv_mpl, "set_mappable",
                        lambda m, title=None: (drawn.append(m), set_mappable(m, title)))
    cfv.figure()
    getattr(cfv, name)(values, coords, edof, dofs_per_node=2, el_type=3, cmap="coolwarm",
                       clim=(-1, 9), colorbar_title="K", **more)
    bar = cfv.colorbar(orientation="horizontal")

    if cfv is cfv_mpl:
        assert drawn[0].get_clim() == (-1, 9)
        assert drawn[0].get_cmap().name == "coolwarm"
        assert bar.ax.get_xlabel() == "K"
    else:
        assert color_range(cfv) == (-1, 9)
        trace = [t for t in cfv.gcf().data if t.type in ("heatmap", "contour")
                 or t.marker.showscale][0]
        trace = trace if trace.type in ("heatmap", "contour") else trace.marker
        assert trace.colorscale[0][1] == "rgb(59,76,192)"        # the first color in coolwarm
        assert trace.colorbar.title.text == "K"
        assert trace.colorbar.orientation == "h"


@pytest.mark.parametrize("cfv", MODULES)
def test_names_of_colors(cfv, mesh):
    coords, edof = mesh[:2]
    values = np.arange(len(edof))
    for cmap in ("viridis", "jet", "RdBu_r", matplotlib.colormaps["coolwarm"]):
        cfv.draw_element_values(values, coords, edof, 2, 3, cmap=cmap)
    with pytest.raises(ValueError, match="no_colors"):
        cfv.draw_element_values(values, coords, edof, 2, 3, cmap="no_colors")


def test_contours_between_the_limits(mesh):
    coords, edof = mesh[:2]
    levels = [0, 2, 4, 6, 8]
    for name in ("draw_nodal_values_contourf", "draw_nodal_values_contour"):
        cfv_mpl.figure()
        getattr(cfv_mpl, name)(coords[:, 0], coords, edof, 4, dofs_per_node=2, clim=(0, 8))
        np.testing.assert_allclose(cfv_mpl.colorbar().mappable.levels, levels)
        cfv_plotly.figure()
        contours = getattr(cfv_plotly, name)(coords[:, 0], coords, edof, 4, dofs_per_node=2,
                                             clim=(0, 8)).data[0].contours
        assert (contours.start, contours.end, contours.size) == (0, 8, 2)


def test_colorscale_is_the_former_name_of_cmap(mesh):
    coords, edof = mesh[:2]
    for name in ("draw_nodal_values_contourf", "draw_nodal_values_shaded"):
        new, old = [getattr(cfv_plotly, name)(coords[:, 0], coords, edof, dofs_per_node=2,
                                              **{argument: "RdBu_r"}).data[-1].colorscale
                    for argument in ("cmap", "colorscale")]
        assert new == old


def test_colorbar_is_for_the_last_values(mesh):
    coords, edof = mesh[:2]
    cfv_mpl.figure()
    cfv_mpl.draw_element_values(np.arange(len(edof)), coords, edof, 2, 3, colorbar_title="old")
    cfv_mpl.figure()
    cfv_mpl.draw_nodal_values_contourf(100*coords[:, 0], coords, edof, dofs_per_node=2)
    bar = cfv_mpl.colorbar()
    assert bar.mappable.get_clim()[1] >= 400
    assert bar.ax.get_ylabel() == ""


# ------------------------------------------------------- figures and text

def test_text():
    cfv_mpl.figure()
    for cfv in MODULES:
        for more in (dict(angle=30), dict(rotation=30)):
            cfv.text("A", (1, 2), color="r", font_size=12, **more)
    for text in plt.gca().texts:
        assert text.get_rotation() == 30
        assert text.get_fontsize() == 12
        assert (text.get_ha(), text.get_va()) == ("left", "baseline")
    for text in cfv_plotly.gcf().layout.annotations:
        assert text.textangle == -30
        assert text.font.size == 16                  # pixels
        assert (text.xanchor, text.yanchor) == ("left", "bottom")


@pytest.mark.parametrize("cfv", MODULES)
def test_figure_numbers(cfv):
    first = cfv.figure(1)
    second = cfv.figure(2)
    assert first is not second
    assert cfv.figure(1) is first and cfv.gcf() is first
    assert cfv.figure(second) is second and cfv.gcf() is second


def test_draw_functions_keep_the_title(mesh):
    for cfv in MODULES:
        cfv.figure()
        cfv.title("Bars")
        cfv.draw_elements(mesh[4], mesh[5])
    assert plt.gca().get_title() == "Bars"
    assert cfv_plotly.gcf().layout.title.text == "Bars"


def test_unknown_axis_option():
    with pytest.raises(ValueError, match="option must be"):
        cfv_plotly.axis("none")


# ------------------------------------------------------- numbers and markers in Plotly

def test_numbers_in_plotly(mesh):
    coords, edof, dofs, bdofs, ex, ey = mesh
    cfv_plotly.draw_node_numbers(coords, nodes=[2, 5])
    cfv_plotly.draw_dof_numbers(coords, dofs, nodes=[2])
    cfv_plotly.draw_element_numbers(ex, ey)
    nodes, dof, elements = cfv_plotly.gcf().data
    assert nodes.text == ("2", "5")
    np.testing.assert_allclose(np.column_stack((nodes.x, nodes.y)), coords[[1, 4]])
    assert dof.text == ("3, 4",)
    assert elements.text == tuple("123456")
    np.testing.assert_allclose(elements.x, ex.mean(axis=1))


def test_numbers_in_plotly_3d(solid):
    coords, edof, dofs, bdofs, _ = solid
    ex, ey, ez = cfc.coordxtr(edof, coords, dofs)
    cfv_plotly.draw_node_numbers(coords)
    cfv_plotly.draw_dof_numbers(coords, dofs, nodes=[64])
    cfv_plotly.draw_element_numbers(ex, ey, elements=[27], ez=ez)
    fig = cfv_plotly.gcf()
    assert len(fig.data[0].z) == len(coords)
    assert fig.data[1].text == ("64",)
    (label,) = fig.layout.scene.annotations
    assert (label.text, label.x, label.y, label.z) == ("27", 2.5, 2.5, 2.5)
    cfv_plotly.clf()
    assert len(fig.layout.scene.annotations) == 0


def test_boundary_markers_are_the_same(mesh):
    coords, edof, dofs, bdofs, ex, ey = mesh
    cfv_mpl.figure()
    for cfv in MODULES:
        cfv.draw_boundary_markers(bdofs, coords, dofs)
    labels = cfv_plotly.gcf().layout.annotations
    assert [t.get_text() for t in plt.gca().texts] == [t.text for t in labels]
    np.testing.assert_allclose([t.xy for t in plt.gca().texts], [(t.x, t.y) for t in labels])
    for scatter, trace in zip(plt.gca().collections, cfv_plotly.gcf().data):
        np.testing.assert_allclose(scatter.get_offsets(), np.column_stack((trace.x, trace.y)))
        assert matplotlib.colors.to_hex(scatter.get_facecolor()[0]) == trace.marker.color


def test_markers_in_plotly_3d(solid):
    coords, edof, dofs, bdofs, element_markers = solid
    ex, ey, ez = cfc.coordxtr(edof, coords, dofs)
    fig = cfv_plotly.figure()
    cfv_plotly.draw_boundary_markers(bdofs, coords, dofs, markers=["left", "top"])
    left, top = fig.data
    assert set(left.x) == {0} and len(left.x) == 16
    assert set(top.z) == {3}
    assert [t.text for t in fig.layout.scene.annotations] == ["left", "top"]

    fig = cfv_plotly.figure()
    element_markers = np.where(ex.mean(axis=1) < 1, 7, 5)
    cfv_plotly.draw_element_markers(ex, ey, element_markers, ez=ez)
    five, seven = [t for t in fig.data if t.type == "mesh3d"]
    assert (min(five.x), max(five.x)) == (1, 3)
    assert (min(seven.x), max(seven.x)) == (0, 1)
    assert [t.text for t in fig.layout.scene.annotations] == ["5", "7"]


# ------------------------------------------------------- 3D

def test_only_the_outside_of_a_solid(solid):
    coords, edof = solid[:2]
    fig = cfv_plotly.draw_mesh(coords, edof, 1, 5)
    surface, lines = fig.data
    assert len(surface.i) == 6*9*2
    assert len(surface.x) == 4**3 - 2**3                 # not the nodes inside


@pytest.mark.parametrize("name", ["draw_nodal_values", "draw_nodal_values_shaded"])
def test_nodal_values_in_3d(solid, name):
    coords, edof = solid[:2]
    values = coords @ [1, 10, 100]
    fig = getattr(cfv_plotly, name)(values, coords, edof, clim=(0, 500))
    surface = fig.data[0]
    np.testing.assert_allclose(surface.intensity,
                               np.column_stack((surface.x, surface.y, surface.z)) @ [1, 10, 100])
    np.testing.assert_allclose(coords[np.array(surface.customdata) - 1, 0], surface.x)
    assert (surface.cmin, surface.cmax) == (0, 500)


def test_tetrahedra():
    coords = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], float)
    edof = [[1, 2, 3, 4], [2, 5, 3, 4]]
    fig = cfv_plotly.draw_nodal_values(range(5), coords, edof)
    assert len(fig.data[0].i) == 2*4 - 2


def test_surface_and_lines_in_3d():
    coords = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 1], [0, 1, 1]], float)
    fig = cfv_plotly.draw_mesh(coords, [[1, 2, 3, 4]], 1, 3)
    assert len(fig.data[0].i) == 2 and set(fig.data[0].z) == {0, 1}
    fig = cfv_plotly.figure()
    cfv_plotly.draw_mesh(coords, [[1, 2], [2, 3]], 1, 1)
    assert [t.type for t in fig.data] == ["scatter3d"]


def test_vis_mpl_does_not_draw_in_3d(solid):
    import calfem.geometry as cfg

    coords, edof = solid[:2]
    advice = "different z. Use calfem.vis_vedo or calfem.vis_plotly"
    for draw in [
        lambda: cfv_mpl.draw_mesh(coords, edof, 1, 5),
        lambda: cfv_mpl.draw_displacements(np.zeros(coords.shape), coords, edof, 1, 5),
        lambda: cfv_mpl.draw_element_values(np.zeros(len(edof)), coords, edof, 1, 5),
        lambda: cfv_mpl.draw_nodal_values(np.zeros(len(coords)), coords, edof, 1, 5),
        lambda: cfv_mpl.draw_node_numbers(coords),
    ]:
        with pytest.raises(ValueError, match=advice):
            draw()

    g = cfg.Geometry()
    g.point([0, 0, 0])
    g.point([1, 0, 1])
    g.spline([0, 1])
    with pytest.raises(ValueError, match="different z. Use calfem.vis_plotly"):
        cfv_mpl.draw_geometry(g)


@pytest.mark.parametrize("cfv", MODULES)
def test_plane_mesh_with_z(cfv, mesh):
    coords, edof = mesh[:2]
    coords = np.column_stack((coords, np.full(len(coords), 2.5)))
    cfv.figure()
    cfv.draw_mesh(coords, edof, 2, 3)
    assert drawn_points(cfv).shape == (len(coords), 2)
    cfv.draw_nodal_values(coords[:, 0], coords, edof, 2)
    cfv.draw_node_numbers(coords)


# ------------------------------------------------------- errors

@pytest.mark.parametrize("cfv", MODULES)
def test_errors(cfv, mesh):
    coords, edof, dofs, bdofs, ex, ey = mesh
    for draw, message in [
        (lambda: cfv.draw_mesh(coords, edof, 1, 3), "Check dofs_per_node"),
        (lambda: cfv.draw_mesh(coords, edof, 2, 7), "el_type 7 can not be drawn"),
        (lambda: cfv.draw_mesh(coords, edof, 2, 5), "4 nodes for each element, but el_type 5"),
        (lambda: cfv.draw_element_values([1, 2], coords, edof, 2, 3),
         "values must have one value for each element"),
        (lambda: cfv.draw_nodal_values([1, 2], coords, edof, 2),
         "values must have one value for each node"),
        (lambda: cfv.draw_nodal_values_contourf(coords[:, 0], coords, edof),
         "Check dofs_per_node"),
        (lambda: cfv.draw_elements(ex, ey[:1]), "ex and ey must have the same shape"),
        (lambda: cfv.draw_node_numbers(coords, [0]), "nodes must be integers"),
        (lambda: cfv.draw_boundary_markers(bdofs, coords, dofs, ["inside"]), "'inside'"),
        (lambda: cfv.draw_element_markers(ex, ey, [1]), "element_markers must have one"),
    ]:
        with pytest.raises(ValueError, match=message):
            draw()
