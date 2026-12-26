# -*- coding: utf-8 -*-
"""
Tests for input and return shapes that are common to the element functions:
lists are accepted, one-value loads can be numbers, and invalid input raises
ValueError.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc


X2, Y2, Z2 = [0.0, 3.0], [0.0, 4.0], [0.0, 1.0]
X3, Y3 = [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]
X4, Y4 = [0.0, 2.0, 2.0, 0.0], [0.0, 0.0, 1.0, 1.0]
X8 = [0.0, 2.0, 2.0, 0.0, 1.0, 2.0, 1.0, 0.0]
Y8 = [0.0, 0.0, 1.0, 1.0, 0.0, 0.5, 1.0, 0.5]
BRICK = (X4*2, Y4*2, [0.0]*4 + [1.0]*4)
EO, EP3 = [0.0, 0.0, 1.0], [2.0, 1.0, 1.0, 1.0, 1.0, 1.0]
K2, K3 = [[2.0, 0.0], [0.0, 3.0]], np.diag([2.0, 3.0, 4.0]).tolist()
D1, D2, D4 = (cfc.hooke(p, 210.0, 0.3).tolist() for p in (1, 2, 4))
ED = (np.arange(24)*0.1)**2


def ed(n):
    return ED[:n].tolist()


# All functions with only lists as input
STIFFNESS = {
    "spring1e": ([2.0],),
    "bar1e": (X2, [2.0, 1.0]),
    "bar1we": (X2, [2.0, 1.0, 1.0]),
    "bar2e": (X2, Y2, [2.0, 1.0]),
    "bar2ge": (X2, Y2, [2.0, 1.0], 0.1),
    "bar3e": (X2, Y2, Z2, [2.0, 1.0]),
    "beam1e": (X2, [2.0, 1.0]),
    "beam1we": (X2, [2.0, 1.0, 1.0]),
    "beam2e": (X2, Y2, [2.0, 1.0, 1.0]),
    "beam2we": (X2, Y2, [2.0, 1.0, 1.0, 1.0, 1.0]),
    "beam2te": (X2, Y2, [2.0, 1.0, 1.0, 1.0, 0.8]),
    "beam2ge": (X2, Y2, [2.0, 1.0, 1.0], 0.1),
    "beam2gxe": (X2, Y2, [2.0, 1.0, 1.0], 0.1),
    "beam3e": (X2, Y2, Z2, EO, EP3),
    "flw2te": (X3, Y3, [1.0], K2),
    "flw2qe": (X4, Y4, [1.0], K2),
    "flw2i4e": (X4, Y4, [1.0, 2], K2),
    "flw2i8e": (X8, Y8, [1.0, 2], K2),
    "flw3i8e": (*BRICK, [2], K3),
    "plante": (X3, Y3, [1, 1.0], D1),
    "planqe": (X4, Y4, [1, 1.0], D1),
    "plani4e": (X4, Y4, [1, 1.0, 2], D1),
    "platre": (X4, Y4, [0.1], D1),
    "soli8e": (*BRICK, [2], D4),
}

LOADS = {
    "beam2e": [5.0, 6.0], "beam2we": [5.0, 6.0], "beam2te": [5.0, 6.0],
    "beam3e": [1.0, 2.0, 3.0, 4.0], "plante": [5.0, 6.0],
    "planqe": [5.0, 6.0], "plani4e": [5.0, 6.0], "soli8e": [1.0, 2.0, 3.0],
}
NO_LOAD = {"spring1e", "bar2ge"}
ONE_VALUE = sorted(set(STIFFNESS) - set(LOADS) - NO_LOAD)

FORCES = {
    "bar1s": (X2, [2.0, 1.0], ed(2)),
    "bar1ws": (X2, [2.0, 1.0, 1.0], ed(2)),
    "bar2s": (X2, Y2, [2.0, 1.0], ed(4)),
    "bar3s": (X2, Y2, Z2, [2.0, 1.0], ed(6)),
    "beam1s": (X2, [2.0, 1.0], ed(4)),
    "beam1ws": (X2, [2.0, 1.0, 1.0], ed(4)),
    "beam2gs": (X2, Y2, [2.0, 1.0, 1.0], ed(6), 0.1),
    "beam2gxs": (X2, Y2, [2.0, 1.0, 1.0], ed(6), 0.1),
    "beam2s": (X2, Y2, [2.0, 1.0, 1.0], ed(6)),
    "beam2ws": (X2, Y2, [2.0, 1.0, 1.0, 1.0, 1.0], ed(6)),
    "beam2ts": (X2, Y2, [2.0, 1.0, 1.0, 1.0, 0.8], ed(6)),
    "beam3s": (X2, Y2, Z2, EO, EP3, ed(12)),
}

# name: (arguments, number of rows, number of columns, returns eci)
STRESSES = {
    "flw2ts": ((X3, Y3, K2, ed(3)), 1, 2, False),
    "flw2qs": ((X4, Y4, [1.0], K2, ed(4)), 1, 2, False),
    "flw2i4s": ((X4, Y4, [1.0, 2], K2, ed(4)), 4, 2, True),
    "flw2i8s": ((X8, Y8, [1.0, 2], K2, ed(8)), 4, 2, True),
    "flw3i8s": ((*BRICK, [2], K3, ed(8)), 8, 3, True),
    "plants": ((X3, Y3, [1, 1.0], D1, ed(6)), 1, 3, False),
    "planqs": ((X4, Y4, [1, 1.0], D1, ed(8)), 1, 3, False),
    "plani4s": ((X4, Y4, [1, 1.0, 2], D1, ed(8)), 4, 3, True),
    "soli8s": ((*BRICK, [2], D4, ed(24)), 8, 6, True),
}


@pytest.mark.parametrize("name", STIFFNESS)
def test_stiffness_without_load(name):
    Ke = getattr(cfc, name)(*STIFFNESS[name])
    assert type(Ke) is np.ndarray
    assert Ke.ndim == 2 and Ke.shape[0] == Ke.shape[1]


@pytest.mark.parametrize("name", sorted(set(STIFFNESS) - NO_LOAD))
def test_stiffness_with_load(name):
    eq = LOADS.get(name, [5.0])
    Ke, fe = getattr(cfc, name)(*STIFFNESS[name], eq)
    assert type(fe) is np.ndarray and fe.shape == (len(Ke), 1)
    assert np.any(fe != 0)
    np.testing.assert_array_equal(
        fe, getattr(cfc, name)(*STIFFNESS[name], np.array(eq))[1])


@pytest.mark.parametrize("name", ONE_VALUE)
def test_one_value_load(name):
    func, args = getattr(cfc, name), STIFFNESS[name]
    np.testing.assert_array_equal(func(*args, 5.0)[1], func(*args, [5.0])[1])
    with pytest.raises(ValueError, match="eq must be one value"):
        func(*args, [5.0, 6.0])


@pytest.mark.parametrize("name", FORCES)
def test_section_forces_accept_lists(name):
    result = getattr(cfc, name)(*FORCES[name])
    es = result[0] if isinstance(result, tuple) else result
    assert type(es) is np.ndarray and es.shape[0] == 2


@pytest.mark.parametrize("name", ["bar1s", "bar1ws", "bar2s", "bar3s", "beam1s",
                                  "beam1ws", "beam2gs", "beam2gxs"])
def test_section_forces_one_value_load(name):
    func, args = getattr(cfc, name), FORCES[name]
    a, b = func(*args, eq=5.0), func(*args, eq=[5.0])
    if name.startswith("beam2g"):
        a, b = a[0], b[0]
    np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("name", STRESSES)
def test_stress_shapes(name):
    args, nrow, ncol, has_eci = STRESSES[name]
    result = getattr(cfc, name)(*args)
    assert len(result) == (3 if has_eci else 2)
    es, et = result[:2]
    assert es.shape == et.shape == (nrow, ncol)
    if has_eci:
        assert result[2].shape == (nrow, 3 if name in ("flw3i8s", "soli8s") else 2)


def test_spring1s():
    for ep in (2.0, [2.0], np.array([2.0])):
        es = cfc.spring1s(ep, [1.0, 4.0])
        assert np.ndim(es) == 0 and es == 6.0


def test_beam2de_prints_nothing(capsys):
    assert len(cfc.beam2de(X2, Y2, [2.0, 1.0, 1.0, 1.0])) == 2
    assert len(cfc.beam2de(X2, Y2, [2.0, 1.0, 1.0, 1.0, 0.1, 0.1])) == 3
    assert capsys.readouterr().out == ""


def test_beam2ds_one_and_several_rows():
    ep = [2.0, 1.0, 1.0, 1.0, 0.1, 0.1]
    es = cfc.beam2ds(X2, Y2, ep, ed(6), ed(6), ed(6))
    assert es.shape == (1, 6)
    rows = [ed(6)]*2
    np.testing.assert_allclose(cfc.beam2ds(X2, Y2, ep, rows, rows, rows),
                               np.vstack([es, es]))


@pytest.mark.parametrize("ptype", [1, 2])
def test_plante_and_plantf_return_columns(ptype):
    _, fe = cfc.plante(X3, Y3, [ptype, 2.0], D1, [6.0, 3.0])
    np.testing.assert_allclose(fe, [[2.0], [1.0]]*3)
    # Internal forces from the stresses equal Ke*ed
    Ke = cfc.plante(X3, Y3, [ptype, 2.0], D1)
    es, _ = cfc.plants(X3, Y3, [ptype, 2.0], D1, ed(6))
    ef = cfc.plantf(X3, Y3, [ptype, 2.0], es)
    np.testing.assert_allclose(ef, Ke @ np.array(ed(6)).reshape(6, 1))


@pytest.mark.parametrize("func, args", [
    (cfc.plante, (X3, Y3, [3, 1.0], D1)),
    (cfc.plante, (X3, Y3, [3, 1.0], D1, [1.0, 1.0])),
    (cfc.plantf, (X3, Y3, [3, 1.0], [1.0, 2.0, 3.0])),
    (cfc.planqe, (X4, Y4, [3, 1.0], D1)),
    (cfc.plani4e, (X4, Y4, [3, 1.0, 2], D1)),
    (cfc.hooke, (5, 210.0, 0.3)),
])
def test_invalid_ptype(func, args):
    with pytest.raises(ValueError, match="ptype"):
        func(*args)


@pytest.mark.parametrize("func, args", [
    (cfc.flw2i4e, (X4, Y4, [1.0, 4], K2)),
    (cfc.flw2i8e, (X8, Y8, [1.0, 4], K2)),
    (cfc.flw3i8e, (*BRICK, [4], K3)),
    (cfc.flw2i4s, (X4, Y4, [1.0, 4], K2, ed(4))),
    (cfc.flw2i8s, (X8, Y8, [1.0, 4], K2, ed(8))),
    (cfc.flw3i8s, (*BRICK, [4], K3, ed(8))),
])
def test_invalid_integration_rule(func, args):
    with pytest.raises(ValueError, match="ir must be"):
        func(*args)


@pytest.mark.parametrize("name", ["flw2te", "flw2qe", "flw3i8e", "platre", "soli8e",
                                  "flw2qs", "flw3i8s", "soli8s"])
def test_one_value_property(name):
    args = STIFFNESS[name] if name in STIFFNESS else STRESSES[name][0]
    i = 3 if "3i8" in name or "soli8" in name else 2
    number = (*args[:i], args[i][0], *args[i + 1:])
    a, b = getattr(cfc, name)(*args), getattr(cfc, name)(*number)
    if isinstance(a, tuple):
        a, b = a[0], b[0]
    np.testing.assert_array_equal(a, b)


ISOPARAMETRIC = ["flw2i4e", "flw2i8e", "flw3i8e", "plani4e", "soli8e",
                 "flw2i4s", "flw2i8s", "flw3i8s", "plani4s", "soli8s"]


@pytest.mark.parametrize("name", ISOPARAMETRIC)
def test_clockwise_nodes(name):
    """Mirrored elements have detJ < 0 and would give Ke with the wrong sign."""
    args = STIFFNESS[name] if name in STIFFNESS else STRESSES[name][0]
    mirrored = ([-x for x in args[0]], *args[1:])
    getattr(cfc, name)(*args)
    with pytest.raises(ValueError, match="detJ is not positive"):
        getattr(cfc, name)(*mirrored)


@pytest.mark.parametrize("name", ["flw2te", "flw2qe", "plante", "planqe", "flw2qs", "planqs"])
def test_clockwise_nodes_triangles(name):
    args = STIFFNESS[name] if name in STIFFNESS else STRESSES[name][0]
    mirrored = ([-x for x in args[0]], *args[1:])
    with pytest.raises(ValueError, match="area is not positive"):
        getattr(cfc, name)(*mirrored)


def test_clockwise_nodes_plantf():
    with pytest.raises(ValueError, match="area is not positive"):
        cfc.plantf([0.0, -1.0, 0.0], Y3, [1, 1.0], [1.0, 2.0, 3.0])


def test_triangle_stress_does_not_depend_on_node_order():
    """The area is not used, so plants and flw2ts accept clockwise nodes."""
    u = np.reshape(ed(6), (3, 2))
    order = [0, 2, 1]
    x, y = np.array(X3)[order], np.array(Y3)[order]
    np.testing.assert_allclose(cfc.plants(x, y, [1, 1.0], D1, u[order].ravel()),
                               cfc.plants(X3, Y3, [1, 1.0], D1, u.ravel()))
    np.testing.assert_allclose(cfc.flw2ts(x, y, K2, u[order, 0]),
                               cfc.flw2ts(X3, Y3, K2, u[:, 0]))


@pytest.mark.parametrize("name", ISOPARAMETRIC)
def test_ep_as_float_array(name):
    """ir can be 2.0, which it becomes when ep is an array."""
    args = STIFFNESS[name] if name in STIFFNESS else STRESSES[name][0]
    i = 3 if "3i8" in name or "soli8" in name else 2
    a = getattr(cfc, name)(*args)
    b = getattr(cfc, name)(*args[:i], np.array(args[i], dtype=float), *args[i + 1:])
    for x, y in zip(np.atleast_1d(a), np.atleast_1d(b)) if not isinstance(a, tuple) else zip(a, b):
        np.testing.assert_array_equal(x, y)


@pytest.mark.parametrize("name", FORCES)
def test_points_along_element(name):
    """Rounding used to give one point too many, for example for L=3.3, nep=11."""
    args = [[0.0, 3.3], *([0.0, 0.0] if a in (Y2, Z2) else a for a in FORCES[name][1:])]
    *_, eci = getattr(cfc, name)(*args, nep=11)
    np.testing.assert_allclose(eci, np.linspace(0, 3.3, 11).reshape(11, 1))


def test_other_invalid_input():
    with pytest.raises(ValueError, match="ep must have"):
        cfc.beam2de(X2, Y2, [2.0, 1.0, 1.0])
    with pytest.raises(ValueError, match="one element at a time"):
        cfc.flw2qs(X4, Y4, [1.0], K2, [ed(4), ed(4)])
