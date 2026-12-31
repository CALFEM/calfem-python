# -*- coding: utf-8 -*-
"""
Tests for plants and flw2ts with one and several elements.

The shape of ex decides if the input is one or several elements, and the
result always has one row per element.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc


EX = np.array([[0.0, 2.0, 0.0], [2.0, 3.0, 0.5]])
EY = np.array([[0.0, 0.0, 1.0], [0.0, 1.5, 1.0]])
K = np.array([[2.0, 0.5], [0.5, 3.0]])

D1 = cfc.hooke(1, 210.0, 0.3)    # plane stress, 3x3
D2 = cfc.hooke(2, 210.0, 0.3)    # plane strain, 4x4

STRESS_CASES = [
    (1, D1),
    (1, np.matrix(D1)),
    (1, D2),                          # 4x4 D in plane stress
    (2, D2),
    (2, D2[np.ix_([0, 1, 3], [0, 1, 3])]),
]


def displacements(ex, ey):
    """Displacements with epsx = 0.01, epsy = 0.02 and gamxy = 0.03 + 0.04"""
    ed = np.zeros((len(ex), 6))
    ed[:, 0::2] = 0.01*ex + 0.03*ey
    ed[:, 1::2] = 0.04*ex + 0.02*ey
    return ed


ED = displacements(EX, EY)*np.array([[1.0], [2.0]])
UD = (1.0 + 3.0*EX - 2.0*EY)*np.array([[1.0], [2.0]])


# Functions with the arguments (ex, ey, ed), the values for ed and the
# number of columns in the result
CASES = [(lambda ex, ey, ed: cfc.flw2ts(ex, ey, K, ed), UD, 2)]
CASES += [(lambda ex, ey, ed, p=p, D=D: cfc.plants(ex, ey, [p, 1.0], D, ed),
           ED, D.shape[1]) for p, D in STRESS_CASES]

each_case = pytest.mark.parametrize("func, ed, ncol", CASES)


@each_case
def test_one_element_gives_one_row(func, ed, ncol):
    es, et = func(EX[0], EY[0], ed[0])
    assert type(es) is np.ndarray and type(et) is np.ndarray
    assert es.shape == et.shape == (1, ncol)


@each_case
def test_several_elements_equal_a_loop(func, ed, ncol):
    es, et = func(EX, EY, ed)
    assert es.shape == et.shape == (2, ncol)
    for i in range(2):
        es_i, et_i = func(EX[i], EY[i], ed[i])
        np.testing.assert_allclose(es[i], es_i[0])
        np.testing.assert_allclose(et[i], et_i[0])


@each_case
def test_input_types_for_one_element(func, ed, ncol):
    expected = func(EX[0], EY[0], ed[0])
    variants = [
        (EX[0].tolist(), EY[0].tolist(), ed[0].tolist()),
        (EX[0], EY[0], ed[:1]),
        (EX[0], EY[0], ed[:1].T),
        (EX[:1], EY[:1], ed[:1]),
        (EX[:1], EY[:1], ed[0]),
    ]
    for variant in variants:
        for result, ref in zip(func(*variant), expected):
            assert result.shape == ref.shape
            np.testing.assert_allclose(result, ref)


@each_case
def test_wrong_shapes_raise(func, ed, ncol):
    with pytest.raises(ValueError, match="so ed must have shape"):
        func(EX[0], EY[0], ed)            # one element, two rows in ed
    with pytest.raises(ValueError, match="so ed must have shape"):
        func(EX, EY, ed[0])               # two elements, one row in ed
    with pytest.raises(ValueError, match="so ey must have shape"):
        func(EX, EY[0], ed)
    with pytest.raises(ValueError, match="ex must have shape"):
        func([0.0, 1.0, 1.0, 0.0], EY[0], ed[0])


def test_flw2ts_linear_field():
    # u = 1 + 3x - 2y in the first element, twice that in the second
    es, et = cfc.flw2ts(EX, EY, K, UD)
    np.testing.assert_allclose(et, [[3.0, -2.0], [6.0, -4.0]])
    np.testing.assert_allclose(es, -et @ K.T)


def test_plants_constant_strain():
    strain = np.array([0.01, 0.02, 0.07])

    es, et = cfc.plants(EX[0], EY[0], [1, 1.0], D1, ED[0])
    np.testing.assert_allclose(et[0], strain)
    np.testing.assert_allclose(es[0], D1 @ strain)

    # A 4x4 D gives the same plane stress, with sigz = 0
    es4, et4 = cfc.plants(EX[0], EY[0], [1, 1.0], D2, ED[0])
    np.testing.assert_allclose(es4[0, [0, 1, 3]], es[0])
    np.testing.assert_allclose(es4[0, 2], 0.0, atol=1e-12)

    # Plane strain has epsz = 0
    es, et = cfc.plants(EX[0], EY[0], [2, 1.0], D2, ED[0])
    np.testing.assert_allclose(et[0], [0.01, 0.02, 0.0, 0.07])


def test_plants_invalid_ptype():
    with pytest.raises(ValueError, match="ptype"):
        cfc.plants(EX[0], EY[0], [3, 1.0], D1, ED[0])


def test_flw2qs_returns_one_row():
    es, et = cfc.flw2qs([0.0, 1.0, 1.0, 0.0], [0.0, 0.0, 1.0, 1.0], [1.0], K,
                        np.array([0.0, 1.0, 1.0, 0.0]))
    np.testing.assert_allclose(et, [[1.0, 0.0]], atol=1e-12)
    np.testing.assert_allclose(es, [[-2.0, -0.5]])
    assert es.shape == et.shape == (1, 2)


@pytest.mark.parametrize("ptype, D", [(1, D1), (2, D2)])
def test_planqs_returns_one_row(ptype, D):
    ex, ey = np.array([0.0, 2.0, 2.0, 0.0]), np.array([0.0, 0.0, 1.0, 1.0])
    ed = np.zeros(8)
    ed[0::2] = 0.01*ex + 0.03*ey
    ed[1::2] = 0.04*ex + 0.02*ey
    strain = [0.01, 0.02, 0.07] if ptype == 1 else [0.01, 0.02, 0.0, 0.07]
    es, et = cfc.planqs(ex, ey, [ptype, 1.0], D, ed)
    np.testing.assert_allclose(et, [strain], atol=1e-12)
    np.testing.assert_allclose(es, [D @ strain])
    assert es.shape == et.shape == (1, len(strain))
