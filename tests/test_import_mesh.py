# -*- coding: utf-8 -*-
"""
Tests for import_mesh in calfem.io, with files that are written by Gmsh.
"""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import gmsh
import numpy as np
import pytest

import calfem.core as cfc
import calfem.geometry as cfg
import calfem.io as cfio
import calfem.mesh as cfm
import calfem.utils as cfu


@pytest.fixture
def session():
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 0)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.5)
    yield gmsh.model
    if gmsh.isInitialized():
        gmsh.finalize()


def save(path):
    gmsh.model.mesh.generate(gmsh.model.getDimension())
    gmsh.write(str(path))
    gmsh.finalize()
    return path


def two_rectangles(names=True):
    """A plate 4 x 1 of two materials, with groups on the left and right sides."""
    occ = gmsh.model.occ
    occ.addRectangle(0, 0, 0, 2, 1)
    occ.addRectangle(2, 0, 0, 2, 1)
    occ.fragment([(2, 1)], [(2, 2)])
    occ.synchronize()

    def lines(x):
        return [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(
            x - 0.01, -0.01, -0.01, x + 0.01, 1.01, 0.01, 1)]

    def group(dim, tags, number, name):
        gmsh.model.addPhysicalGroup(dim, tags, number, name if names else "")

    group(2, [1], 7, "steel")
    group(2, [2], 8, "wood")
    group(1, lines(0), 10, "fixed")
    group(1, lines(4), 20, "loaded")
    # The same lines in a second group, together with others
    group(1, lines(0) + lines(4), 30, "ends")


def areas(ex, ey):
    return 0.5*np.sum(ex*np.roll(ey, -1, axis=1) - ey*np.roll(ex, -1, axis=1), axis=1)


@pytest.mark.parametrize("version", [2.2, 4.1])
@pytest.mark.parametrize("recombine, order, n_nodes", [(0, 1, 3), (1, 1, 4), (0, 2, 6), (1, 2, 8)])
def test_groups(session, tmp_path, version, recombine, order, n_nodes):
    gmsh.option.setNumber("Mesh.MshFileVersion", version)
    gmsh.option.setNumber("Mesh.RecombineAll", recombine)
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
    two_rectangles()
    coords, edof, dofs, bdofs, markers = cfio.import_mesh(save(tmp_path / "part.msh"), 2)

    # The arrays fit together
    assert not gmsh.isInitialized()
    assert coords.shape[1] == 2
    assert edof.shape[1] == 2*n_nodes
    np.testing.assert_array_equal(dofs, np.arange(1, 2*len(coords) + 1).reshape(-1, 2))
    np.testing.assert_array_equal(np.unique(edof), dofs.ravel())

    # Each element is in the right material, and they cover the plate
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    corners = 3 if n_nodes in [3, 6] else 4
    np.testing.assert_array_equal(markers, np.where(ex.mean(axis=1) < 2, 7, 8))
    area = areas(ex[:, :corners], ey[:, :corners])
    assert (area > 0).all()
    assert area.sum() == pytest.approx(4)

    # The groups have the right nodes
    x = coords[:, 0]
    assert set(bdofs) == {"fixed", "loaded", "ends"}
    assert bdofs["fixed"] == dofs[np.isclose(x, 0)].ravel().tolist()
    assert bdofs["loaded"] == dofs[np.isclose(x, 4)].ravel().tolist()
    assert bdofs["ends"] == dofs[np.isclose(x, 0) | np.isclose(x, 4)].ravel().tolist()


@pytest.mark.parametrize("version", [2.2, 4.1])
def test_calculation(session, tmp_path, version):
    """Heat flow through the plate: supports and load are found with their names"""
    gmsh.option.setNumber("Mesh.MshFileVersion", version)
    two_rectangles()
    coords, edof, dofs, bdofs, markers = cfio.import_mesh(save(tmp_path / "part.msh"))

    conductivity = {7: 1.0, 8: 2.0}
    K = np.zeros((dofs.size, dofs.size))
    f = np.zeros((dofs.size, 1))
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    for eltopo, elx, ely, marker in zip(edof, ex, ey, markers):
        K = cfc.assem(eltopo, K, cfc.flw2te(elx, ely, 1.0, conductivity[marker]*np.eye(2)))
    cfu.apply_edge_load(edof, coords, dofs, bdofs, f, "loaded", 3.0)
    bc, bc_val = cfu.apply_bc(bdofs, np.array([], int), np.array([]), "fixed", 0.0)
    a, _ = cfc.solveq(K, f, bc, bc_val)

    x = coords[:, 0]
    np.testing.assert_allclose(a[:, 0], np.where(x < 2, 3*x, 6 + 1.5*(x - 2)), atol=1e-12)


@pytest.mark.parametrize("version", [2.2, 4.1])
def test_groups_without_names(session, tmp_path, version):
    gmsh.option.setNumber("Mesh.MshFileVersion", version)
    two_rectangles(names=False)
    coords, _, dofs, bdofs, markers = cfio.import_mesh(save(tmp_path / "part.msh"))
    assert set(bdofs) == {10, 20, 30}
    assert bdofs[30] == sorted(bdofs[10] + bdofs[20])
    assert set(markers) == {7, 8}


def test_no_groups(session, tmp_path):
    session.occ.addRectangle(0, 0, 0, 1, 1)
    session.occ.synchronize()
    _, edof, _, bdofs, markers = cfio.import_mesh(save(tmp_path / "part.msh"))
    assert bdofs == {}
    np.testing.assert_array_equal(markers, np.zeros(len(edof)))


@pytest.mark.parametrize("structured", [False, True])
def test_volumes(session, tmp_path, structured):
    box = session.occ.addBox(0, 0, 0, 1, 1, 1)
    session.occ.synchronize()
    if structured:
        session.mesh.setTransfiniteAutomatic()
    bottom = session.getEntitiesInBoundingBox(-.1, -.1, -.1, 1.1, 1.1, .1, 2)
    session.addPhysicalGroup(3, [box], 5, "concrete")
    session.addPhysicalGroup(2, [bottom[0][1]], 1, "ground")
    coords, edof, dofs, bdofs, markers = cfio.import_mesh(save(tmp_path / "box.msh"), 3)

    assert coords.shape[1] == 3
    assert edof.shape[1] == (24 if structured else 12)
    assert set(markers) == {5}
    assert bdofs == {"ground": dofs[np.isclose(coords[:, 2], 0)].ravel().tolist()}


@pytest.mark.parametrize("recombine, order", [(0, 1), (1, 1), (0, 2), (1, 2)])
def test_clockwise_elements(session, tmp_path, recombine, order):
    """The elements in the file follow the direction of the surface"""
    gmsh.option.setNumber("Mesh.RecombineAll", recombine)
    gmsh.option.setNumber("Mesh.ElementOrder", order)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
    geo = session.geo
    points = [geo.addPoint(x, y, 0) for x, y in [(0, 0), (0, 1), (1, 1), (1, 0)]]
    geo.addPlaneSurface([geo.addCurveLoop(
        [geo.addLine(points[i], points[(i + 1) % 4]) for i in range(4)])])
    geo.synchronize()
    session.addPhysicalGroup(2, [1], 1)
    session.addPhysicalGroup(1, [1], 2)
    path = save(tmp_path / "part.msh")

    coords, edof, dofs, bdofs, _ = cfio.import_mesh(path)
    ex, ey = cfc.coordxtr(edof, coords, dofs)
    corners = 4 if recombine else 3
    area = areas(ex[:, :corners], ey[:, :corners])
    assert (area > 0).all()
    assert area.sum() == pytest.approx(1)
    if order == 2:
        for i in range(corners):
            j = (i + 1) % corners
            np.testing.assert_allclose(ex[:, corners + i], (ex[:, i] + ex[:, j])/2, atol=1e-9)
            np.testing.assert_allclose(ey[:, corners + i], (ey[:, i] + ey[:, j])/2, atol=1e-9)


def test_same_mesh_as_the_mesh_generator(tmp_path):
    """The file that GmshMesh writes gives the same variables"""
    g = cfg.Geometry()
    for point in [[0, 0], [2, 0], [2, 1], [0, 1]]:
        g.point(point)
    for i in range(4):
        g.line([i, (i + 1) % 4], marker=i + 1)
    g.surface([0, 1, 2, 3], marker=5)
    expected = cfm.GmshMesh(g, el_type=16, dofs_per_node=2, el_size_factor=0.3,
                            mesh_dir=str(tmp_path)).create()
    mesh = cfio.import_mesh(tmp_path / "meshFile.msh", 2)

    assert mesh[3] == expected[3]
    for i in [0, 1, 2, 4]:
        np.testing.assert_array_equal(mesh[i], expected[i])


def test_nodes_without_elements(session, tmp_path):
    """The center of a circle has a node if it belongs to a group"""
    geo = session.geo
    center, *points = [geo.addPoint(x, y, 0) for x, y in [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1)]]
    arcs = [geo.addCircleArc(points[i], center, points[(i + 1) % 4]) for i in range(4)]
    inner = [geo.addPoint(x, y, 0) for x, y in [(-.5, -.5), (.5, -.5), (.5, .5), (-.5, .5)]]
    lines = [geo.addLine(inner[i], inner[(i + 1) % 4]) for i in range(4)]
    geo.addPlaneSurface([geo.addCurveLoop(arcs), geo.addCurveLoop(lines)])
    geo.synchronize()
    session.addPhysicalGroup(2, [1], 1, "plate")
    session.addPhysicalGroup(0, [center, points[0]], 2, "points")
    coords, edof, dofs, bdofs, _ = cfio.import_mesh(save(tmp_path / "ring.msh"))

    assert np.linalg.norm(coords, axis=1).min() > 0.49
    np.testing.assert_array_equal(np.unique(edof), dofs.ravel())
    assert len(bdofs["points"]) == 1
    np.testing.assert_allclose(coords[bdofs["points"][0] - 1], [1, 0], atol=1e-12)


def test_open_session_is_unchanged(session, tmp_path):
    two_rectangles()
    path = save(tmp_path / "part.msh")
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 1)
    gmsh.model.add("my model")
    gmsh.model.occ.addPoint(0, 0, 0)
    gmsh.model.occ.synchronize()
    models = gmsh.model.list()
    cfio.import_mesh(path)
    assert gmsh.model.list() == models
    assert gmsh.model.getCurrent() == "my model"
    assert gmsh.option.getNumber("General.Verbosity") == 1


def test_code_in_the_mesh_guide(session, tmp_path, monkeypatch):
    two_rectangles()
    save(tmp_path / "part.msh")
    monkeypatch.chdir(tmp_path)
    page = (root_dir / "docs/docs/mesh_guide.md").read_text(encoding="utf-8")
    section = page[page.index("## Import a mesh from Gmsh"):page.index("## Complete example")]
    code = re.findall(r"``` Python\n(.*?)```", section, re.DOTALL)
    assert len(code) == 1
    variables = {"np": np, "cfu": cfu}
    exec(code[0], variables)
    assert len(variables["bc"]) > 0
    assert variables["f"].sum() == pytest.approx(1000)


# ----- Errors -------------------------------------------------------

def test_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError, match="part.msh does not exist"):
        cfio.import_mesh(tmp_path / "part.msh")
    assert not gmsh.isInitialized()


@pytest.mark.parametrize("version", [2.2, 4.1])
def test_element_in_two_groups(session, tmp_path, version):
    gmsh.option.setNumber("Mesh.MshFileVersion", version)
    two_rectangles()
    session.addPhysicalGroup(2, [1, 2], 9, "all")
    with pytest.raises(ValueError, match="elements that belong to steel and all"):
        cfio.import_mesh(save(tmp_path / "part.msh"))
    assert not gmsh.isInitialized()


def test_mixed_elements(session, tmp_path):
    two_rectangles()
    session.mesh.setRecombine(2, 1)
    session.mesh.setTransfiniteSurface(1)
    with pytest.raises(ValueError, match="The file has Triangle 3, Quadrilateral 4"):
        cfio.import_mesh(save(tmp_path / "part.msh"))


def test_no_elements(session, tmp_path):
    session.occ.addLine(session.occ.addPoint(0, 0, 0), session.occ.addPoint(1, 0, 0))
    session.occ.synchronize()
    with pytest.raises(ValueError, match="no surface or volume elements"):
        cfio.import_mesh(save(tmp_path / "part.msh"))
