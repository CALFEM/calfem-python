# -*- coding: utf-8 -*-
"""
Tests for the meshers in calfem.structured.
"""

import importlib
import re
import sys
from pathlib import Path

import numpy as np
import pytest

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))
sys.path.insert(0, str(Path(__file__).parent))

import calfem.core as cfc
import calfem.structured as cfst
import calfem.utils as cfu
from test_mesh import check_mesh_arrays

X = [0, 0.1, 0.4, 1, 2]
Y = [-1, 0, 0.5]
Z = [0, 1, 3]

NODES = {2: 3, 3: 4, 16: 8}


@pytest.mark.parametrize("dofs_per_node", [1, 2])
@pytest.mark.parametrize("el_type", [2, 3, 16])
def test_rect_mesh(el_type, dofs_per_node):
    mesh = cfst.rect_mesh(X, Y, el_type, dofs_per_node)
    check_mesh_arrays(mesh, dofs_per_node, NODES[el_type], 2, 2*1.5)
    coords, edof, dofs, bdofs, element_markers = mesh

    assert len(edof) == (16 if el_type == 2 else 8)
    assert (element_markers == 0).all()
    x, y = coords.T
    for name, on_side in [("left", x == 0), ("right", x == 2), ("bottom", y == -1), ("top", y == 0.5)]:
        assert bdofs[name] == dofs[on_side].ravel().tolist()
    assert len(bdofs) == 4


def test_nodes_in_the_middle_of_the_sides():
    coords, edof, *_ = cfst.rect_mesh(X, Y, 16)
    corners, middle = coords[edof[:, :4] - 1], coords[edof[:, 4:] - 1]
    np.testing.assert_allclose(middle, (corners + np.roll(corners, -1, axis=1))/2)


@pytest.mark.parametrize("dofs_per_node", [1, 3])
def test_box_mesh(dofs_per_node):
    mesh = cfst.box_mesh(X, Y, Z, dofs_per_node)
    check_mesh_arrays(mesh, dofs_per_node, 8, 3, 2*1.5*3)
    coords, edof, dofs, bdofs, element_markers = mesh

    x, y, z = coords.T
    for name, on_side in [("left", x == 0), ("right", x == 2), ("front", y == -1), ("back", y == 0.5),
                          ("bottom", z == 0), ("top", z == 3)]:
        assert bdofs[name] == dofs[on_side].ravel().tolist()
    assert len(bdofs) == 6


@pytest.mark.parametrize("el_type, element, ep", [
    (2, cfc.flw2te, 1), (3, cfc.flw2i4e, [1, 2]), (16, cfc.flw2i8e, [1, 3])])
def test_linear_temperature_in_2d(el_type, element, ep):
    coords, edof, dofs, bdofs, _ = cfst.rect_mesh(X, Y, el_type)
    K, f = np.zeros((dofs.size, dofs.size)), np.zeros((dofs.size, 1))
    for eltopo, elx, ely in zip(edof, *cfc.coordxtr(edof, coords, dofs)):
        cfc.assem(eltopo, K, element(elx, ely, ep, np.eye(2)))
    bc, bc_val = cfu.apply_bc(bdofs, np.array([], int), np.array([]), "left", 100.0)
    bc, bc_val = cfu.apply_bc(bdofs, bc, bc_val, "right", 0.0)
    a, r = cfc.solveq(K, f, bc, bc_val)
    np.testing.assert_allclose(a[:, 0], 50*(2 - coords[:, 0]), atol=1e-9)


def test_bar_in_tension_in_3d():
    coords, edof, dofs, bdofs, _ = cfst.box_mesh(X, Y, Z, 3)
    K, f = np.zeros((dofs.size, dofs.size)), np.zeros((dofs.size, 1))
    for eltopo, elx, ely, elz in zip(edof, *cfc.coordxtr(edof, coords, dofs)):
        cfc.assem(eltopo, K, cfc.soli8e(elx, ely, elz, 2, cfc.hooke(4, 10, 0.25)))
    bc, bc_val = np.array([], int), np.array([])
    for name, dimension, value in [("left", 1, 0), ("front", 2, 0), ("bottom", 3, 0), ("right", 1, 0.2)]:
        bc, bc_val = cfu.apply_bc_3d(bdofs, bc, bc_val, name, value, dimension)
    a, r = cfc.solveq(K, f, bc, bc_val)
    # The strain is 0.1 in x and -0.025 in y and z
    expected = coords*[0.1, -0.025, -0.025] - [0, 0.025, 0]
    np.testing.assert_allclose(a.reshape(-1, 3), expected, atol=1e-12)
    np.testing.assert_allclose(r[np.array(bdofs["right"][::3]) - 1].sum(), 10*0.1*1.5*3)


@pytest.mark.parametrize("args, message", [
    ((5, Y), "x must"), (([0], Y), "x must"), ((X, [0, 1, 1]), "y must"), ((X, [1, 0]), "y must"),
    ((X, Y, 5), "el_type must")])
def test_invalid_input(args, message):
    with pytest.raises(ValueError, match=message):
        cfst.rect_mesh(*args)
    with pytest.raises(ValueError, match="z must"):
        cfst.box_mesh(X, Y, 3)


def test_works_without_gmsh(monkeypatch):
    # Import the modules again, now without Gmsh
    for name in [name for name in sys.modules if name.split(".")[0] == "calfem"]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.setitem(sys.modules, "gmsh", None)

    with pytest.raises(ImportError):
        importlib.import_module("calfem.mesh")

    structured = importlib.import_module("calfem.structured")
    assert structured is not cfst
    assert len(structured.rect_mesh([0, 1], [0, 1])) == 5
    importlib.import_module("calfem.utils")
    importlib.import_module("calfem.vis_mpl")


def test_ring_example(capsys, monkeypatch):
    monkeypatch.setenv("CFV_NO_BLOCK", "YES")
    import matplotlib
    import matplotlib.pyplot as plt
    matplotlib.use("Agg")
    exec((root_dir / "examples/exs_flw_ring.py").read_text(encoding="utf-8"), {})
    plt.close("all")
    errors = [float(line.split()[1]) for line in capsys.readouterr().out.splitlines()[1:4]]
    # Half as large elements give a fourth of the error
    np.testing.assert_allclose(errors, [0.0298, 0.0075, 0.0019], atol=1e-4)


def test_code_in_the_mesh_guide():
    page = (root_dir / "docs/docs/mesh_guide.md").read_text(encoding="utf-8")
    section = page[page.index("## Rectangles and boxes"):page.index("## Loads along an edge")]
    code = re.findall(r"``` Python\n(.*?)```", section, re.DOTALL)
    assert len(code) == 4
    variables = {"np": np, "cfc": cfc, "cfu": cfu, "bc": np.array([], int), "bc_val": np.array([])}
    for block in code[:3]:
        exec(block, variables)
    assert (variables["bc_val"] == 100).all() and len(variables["bc"]) == 6
    assert variables["element_markers"].sum() == 25
    exec(code[3], variables)
    np.testing.assert_allclose(np.hypot(*variables["coords"].T).max(), 2)
