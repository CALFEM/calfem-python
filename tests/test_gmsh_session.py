# -*- coding: utf-8 -*-
"""
Tests that the mesh generator cleans up after itself, also after an error and in a Gmsh
session that the script has opened.
"""

import sys
import tempfile
import threading
import warnings
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import gmsh
import numpy as np
import pytest

import calfem.geometry as cfg
import calfem.mesh as cfm


def rectangle():
    g = cfg.Geometry()
    for point in [[0, 0], [2, 0], [2, 1], [0, 1]]:
        g.point(point)
    for i in range(4):
        g.line([i, (i + 1) % 4], marker=i + 1)
    g.surface([0, 1, 2, 3])
    return g


def box():
    g = cfg.Geometry()
    for z in [0, 1]:
        for x, y in [[0, 0], [1, 0], [1, 1], [0, 1]]:
            g.point([x, y, z])
    for a, b in [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4],
                 [0, 4], [1, 5], [2, 6], [3, 7]]:
        g.line([a, b])
    for lines in [[0, 1, 2, 3], [4, 5, 6, 7], [0, 9, 4, 8], [1, 10, 5, 9], [2, 11, 6, 10],
                  [3, 8, 7, 11]]:
        g.surface(lines)
    g.volume([0, 1, 2, 3, 4, 5])
    return g


def make_mesh(**arguments):
    return cfm.GmshMesh(rectangle(), **{"el_size_factor": 0.3, **arguments})


@pytest.fixture
def temp_dir(tmp_path, monkeypatch):
    """An empty directory for temporary files"""
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    return tmp_path


@pytest.fixture
def session():
    """A Gmsh session with a model, as in a script that uses Gmsh"""
    gmsh.initialize()
    gmsh.option.setNumber("General.Verbosity", 1)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.7)
    gmsh.model.add("my model")
    gmsh.model.occ.addRectangle(0, 0, 0, 1, 1)
    gmsh.model.occ.synchronize()
    yield
    gmsh.finalize()


def assert_same_mesh(mesh, expected):
    for a, b in zip(mesh, expected):
        if isinstance(a, dict):
            assert a == b
        else:
            np.testing.assert_array_equal(a, b)


def test_closed_after_a_mesh(temp_dir):
    make_mesh().create()
    assert not gmsh.isInitialized()
    assert list(temp_dir.iterdir()) == []


@pytest.mark.parametrize("arguments, message", [
    ({"meshing_algorithm": "del2"}, "Unknown meshing_algorithm 'del2'"),
    ({"el_type": 5}, "gives no elements in this 2D geometry"),
])
def test_closed_after_an_error(temp_dir, arguments, message):
    with pytest.raises(ValueError, match=message):
        make_mesh(**arguments).create()
    assert not gmsh.isInitialized()
    assert list(temp_dir.iterdir()) == []


def test_mesh_dir_is_kept(tmp_path):
    make_mesh(mesh_dir=str(tmp_path / "a" / "b")).create()
    assert sorted(p.name for p in (tmp_path / "a" / "b").iterdir()) == [
        "meshFile.msh", "tempGeometry.geo"]


@pytest.mark.parametrize("error", [False, True])
def test_open_session_is_unchanged(session, error):
    mesh = make_mesh(el_type=16, clcurv=True, min_size=0.1, max_size=0.4,
                     meshing_algorithm="wrong" if error else "del2d")
    mesh.gmsh_options["Mesh.Smoothing"] = 5
    names = ["General.Verbosity", "Mesh.Smoothing", *cfm.GmshMesh._GMSH_DEFAULTS]
    options = [gmsh.option.getNumber(name) for name in names]
    models = gmsh.model.list()

    if error:
        with pytest.raises(ValueError):
            mesh.create()
    else:
        mesh.create()

    assert gmsh.isInitialized()
    assert [gmsh.option.getNumber(name) for name in names] == options
    assert gmsh.model.list() == models
    assert gmsh.model.getCurrent() == "my model"
    assert gmsh.model.getEntities(2) == [(2, 1)]


@pytest.mark.parametrize("initialize_gmsh", [True, False])
def test_same_meshes_in_an_open_session(initialize_gmsh):
    """An 8 node mesh used to change the following meshes, and quads made triangles to quads"""
    arguments = [{"el_type": 16, "max_size": 0.2}, {"el_type": 3}, {"el_type": 2},
                 {"el_type": 9, "meshing_algorithm": "meshadapt"}, {"el_type": 2}]
    expected = [make_mesh(**a).create() for a in arguments]

    gmsh.initialize()
    try:
        for a, reference in zip(arguments, expected):
            mesh = make_mesh(**a)
            mesh.initialize_gmsh = initialize_gmsh
            assert_same_mesh(mesh.create(), reference)
    finally:
        gmsh.finalize()


@pytest.mark.parametrize("name", ["", "empty"])
def test_empty_model_in_an_open_session(name):
    """Gmsh puts the mesh in the current model if that is empty"""
    gmsh.initialize()
    try:
        if name:
            gmsh.model.add(name)
        models = gmsh.model.list()
        make_mesh().create()
        assert gmsh.model.list() == models
        assert gmsh.model.getCurrent() == name
        assert gmsh.model.getEntities() == []
    finally:
        gmsh.finalize()


def test_keep_the_mesh_in_gmsh(session):
    mesh = make_mesh()
    mesh.initialize_gmsh = False
    coords = mesh.create()[0]
    assert gmsh.model.getCurrent() != "my model"
    assert len(gmsh.model.mesh.getNodes()[0]) == len(coords)


def test_same_tetrahedra_in_an_open_session():
    """Gmsh 5 has another default algorithm in 3D than Gmsh 4"""
    expected = cfm.GmshMesh(box(), el_type=4, el_size_factor=0.3).create()
    gmsh.initialize()
    try:
        assert_same_mesh(cfm.GmshMesh(box(), el_type=4, el_size_factor=0.3).create(), expected)
    finally:
        gmsh.finalize()


def test_mesh_in_a_thread():
    expected = make_mesh().create()
    result = []
    thread = threading.Thread(target=lambda: result.extend(make_mesh().create()))
    thread.start()
    thread.join()
    assert_same_mesh(result, expected)


def test_warning_for_arguments_that_are_not_used():
    with pytest.warns(UserWarning, match="gmsh_exec_path is not used"):
        make_mesh(gmsh_exec_path="gmsh.exe").create()
    with pytest.warns(UserWarning, match="additional_options is not used"):
        make_mesh(additional_options="-smooth 5").create()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        make_mesh().create()
