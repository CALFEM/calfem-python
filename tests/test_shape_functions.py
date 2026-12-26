# -*- coding: utf-8 -*-
"""
Tests for gauss_points and the shape functions.

The elements in calfem.core have their own copy of the shape functions, so that each
element can be read from top to bottom. The tests here show that the copies agree.
"""

import re
import sys
from pathlib import Path

import numpy as np
import pytest

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import calfem.core as cfc

SQUARE = [[-1, -1], [1, -1], [1, 1], [-1, 1]]
SIDES = [[0, -1], [1, 0], [0, 1], [-1, 0]]
CUBE = [[x, y, z] for z in (-1, 1) for x, y in SQUARE]

NODES = {"shape2i4": SQUARE, "shape2i8": SQUARE + SIDES, "shape3i8": CUBE}

# Distorted elements
MOVE = np.random.default_rng(1).uniform(-0.15, 0.15, (8, 3))
COORDS = {name: 1.5*np.array(nodes) + MOVE[:len(nodes), :len(nodes[0])]
          for name, nodes in NODES.items()}


@pytest.mark.parametrize("name", NODES)
def test_one_in_own_node_and_zero_in_the_others(name):
    values = np.vstack([getattr(cfc, name)(*node)[0] for node in NODES[name]])
    np.testing.assert_allclose(values, np.eye(len(NODES[name])), atol=1e-14)


@pytest.mark.parametrize("name", NODES)
def test_sum_and_derivatives(name):
    shape = getattr(cfc, name)
    dim = len(NODES[name][0])
    point = np.array([0.3, -0.6, 0.2])[:dim]
    N, dNr = shape(*point)

    assert N.shape == (1, len(NODES[name]))
    assert dNr.shape == (dim, len(NODES[name]))
    np.testing.assert_allclose(N.sum(), 1)

    h = 1e-5
    for i in range(dim):
        step = h*np.eye(dim)[i]
        numerical = (shape(*(point + step))[0] - shape(*(point - step))[0])/(2*h)
        np.testing.assert_allclose(dNr[i], numerical[0], atol=1e-9)


@pytest.mark.parametrize("dim", [1, 2, 3])
@pytest.mark.parametrize("ir", [1, 2, 3])
def test_gauss_points_integrate_polynomials(ir, dim):
    points = cfc.gauss_points(ir, dim)
    assert points.shape == (ir**dim, dim + 1)

    # Exact up to degree 2*ir - 1 in each direction
    for power in np.ndindex(*[2*ir]*dim):
        exact = np.prod([2/(p + 1) if p % 2 == 0 else 0 for p in power])
        result = np.prod(points[:, :dim]**np.array(power), axis=1) @ points[:, dim]
        np.testing.assert_allclose(result, exact, atol=1e-13)


@pytest.mark.parametrize("ir, dim, name", [(4, 2, "ir"), (0, 1, "ir"), (2, 4, "dim"), (2, 0, "dim")])
def test_gauss_points_invalid_input(ir, dim, name):
    with pytest.raises(ValueError, match=name):
        cfc.gauss_points(ir, dim)


def test_gauss_points_have_the_order_of_eci():
    for name, function, ep in [("shape2i4", cfc.flw2i4s, lambda ir: [1, ir]),
                               ("shape2i8", cfc.flw2i8s, lambda ir: [1, ir]),
                               ("shape3i8", cfc.flw3i8s, lambda ir: ir)]:
        coords = COORDS[name]
        n, dim = coords.shape
        for ir in (2, 3):
            eci = function(*coords.T, ep(ir), np.eye(dim), np.zeros(n))[2]
            own = [(getattr(cfc, name)(*p[:-1])[0] @ coords)[0] for p in cfc.gauss_points(ir, dim)]
            np.testing.assert_allclose(own, eci, atol=1e-13)


def own_flow_element(name, ir, D, q):
    """Ke and fe with thickness 1."""
    coords = COORDS[name]
    n, dim = coords.shape
    Ke, fe = np.zeros((n, n)), np.zeros((n, 1))
    for *point, w in cfc.gauss_points(ir, dim):
        N, dNr = getattr(cfc, name)(*point)
        JT = dNr @ coords
        B = np.linalg.inv(JT) @ dNr
        Ke += B.T @ D @ B * np.linalg.det(JT)*w
        fe += N.T * q * np.linalg.det(JT)*w
    return Ke, fe


def own_solid_element(name, ir, D, b):
    """Ke and fe with thickness 1."""
    coords = COORDS[name]
    n, dim = coords.shape
    Ke, fe = np.zeros((dim*n, dim*n)), np.zeros((dim*n, 1))
    for *point, w in cfc.gauss_points(ir, dim):
        Ni, dNr = getattr(cfc, name)(*point)
        JT = dNr @ coords
        dNx = np.linalg.inv(JT) @ dNr
        pairs = [(0, 1)] if dim == 2 else [(0, 1), (0, 2), (1, 2)]
        B, N = np.zeros((len(D), dim*n)), np.zeros((dim, dim*n))
        for i in range(dim):
            B[i, i::dim] = dNx[i]
            N[i, i::dim] = Ni
        for row, (i, j) in enumerate(pairs, start=dim):
            B[row, i::dim] = dNx[j]
            B[row, j::dim] = dNx[i]
        Ke += B.T @ D @ B * np.linalg.det(JT)*w
        fe += N.T @ np.reshape(b, (dim, 1)) * np.linalg.det(JT)*w
    return Ke, fe


@pytest.mark.parametrize("element, ir", [
    (element, ir)
    for element in ["flw2i4e", "flw2i8e", "flw3i8e", "plani4e", "soli8e"]
    for ir in (1, 2, 3)
    if (element, ir) != ("flw3i8e", 1)    # not allowed in flw3i8e
])
def test_same_result_as_the_element(element, ir):
    function = getattr(cfc, element)
    D2 = np.array([[2.0, 0.5], [0.5, 3.0]])
    D3 = np.array([[2.0, 0.5, 0.0], [0.5, 3.0, 0.2], [0.0, 0.2, 4.0]])

    if element.startswith("flw"):
        name = element.replace("flw", "shape")[:-1]
        D, ep = (D3, ir) if element == "flw3i8e" else (D2, [1, ir])
        expected = function(*COORDS[name].T, ep, D, 5.0)
        actual = own_flow_element(name, ir, D, 5.0)
    elif element == "plani4e":
        D = cfc.hooke(1, 10, 0.3)
        expected = function(*COORDS["shape2i4"].T, [1, 1, ir], D, [2, -3])
        actual = own_solid_element("shape2i4", ir, D, [2, -3])
    else:
        D = cfc.hooke(4, 10, 0.3)
        expected = function(*COORDS["shape3i8"].T, ir, D, [2, -3, 1])
        actual = own_solid_element("shape3i8", ir, D, [2, -3, 1])

    for a, e in zip(actual, expected):
        np.testing.assert_allclose(a, e, atol=1e-12)


def test_code_in_the_documentation(capsys):
    page = (root_dir / "docs/docs/own_element.md").read_text(encoding="utf-8")
    blocks = re.findall(r"```python\n(.*?)```", page, re.DOTALL)
    assert len(blocks) == 4
    exec("\n".join(blocks), {})
    out = capsys.readouterr().out
    assert out.split()[:4] == ["True"]*4
    assert out.count("  ok  ") == 5 and "WRONG" not in out
