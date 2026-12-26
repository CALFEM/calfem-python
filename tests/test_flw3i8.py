# -*- coding: utf-8 -*-
"""
Tests for the integration rules in flw3i8e and flw3i8s.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc


D = np.array([[2.0, 0.5, 0.0], [0.5, 3.0, 0.2], [0.0, 0.2, 4.0]])

# Brick 2 x 1 x 3, volume 6
EX = np.array([0.0, 2.0, 2.0, 0.0, 0.0, 2.0, 2.0, 0.0])
EY = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0])
EZ = np.array([0.0, 0.0, 0.0, 0.0, 3.0, 3.0, 3.0, 3.0])

# The same brick with moved corners
DX = EX + np.array([0.0, 0.2, -0.1, 0.0, 0.1, 0.0, 0.3, -0.1])
DY = EY + np.array([0.1, 0.0, 0.2, 0.0, 0.0, -0.1, 0.0, 0.1])
DZ = EZ + np.array([0.0, 0.1, 0.0, -0.2, 0.3, 0.0, 0.1, 0.0])

CORNERS = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                    [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]])


def reference(ex, ey, ez, ir, q):
    """Ke, fe and Gauss points with the points and weights from NumPy."""
    points, weights = np.polynomial.legendre.leggauss(ir)
    coords = np.column_stack((ex, ey, ez))
    Ke, fe, eci = np.zeros((8, 8)), np.zeros((8, 1)), []
    for zet, wz in zip(points, weights):
        for eta, wy in zip(points, weights):
            for xsi, wx in zip(points, weights):
                a = 1 + CORNERS*[xsi, eta, zet]
                N = a.prod(axis=1)/8
                dN = np.array([CORNERS[:, 0]*a[:, 1]*a[:, 2],
                               CORNERS[:, 1]*a[:, 0]*a[:, 2],
                               CORNERS[:, 2]*a[:, 0]*a[:, 1]])/8
                J = dN @ coords
                B = np.linalg.solve(J, dN)
                dV = np.linalg.det(J)*wx*wy*wz
                Ke += B.T @ D @ B*dV
                fe += N.reshape(8, 1)*q*dV
                eci.append(N @ coords)
    return Ke, fe, np.array(eci)


@pytest.mark.parametrize("ir", [2, 3])
@pytest.mark.parametrize("coords", [(EX, EY, EZ), (DX, DY, DZ)])
def test_flw3i8e_against_reference(ir, coords):
    Ke, fe = cfc.flw3i8e(*coords, [ir], D, 5.0)
    Ke_ref, fe_ref, _ = reference(*coords, ir, 5.0)
    np.testing.assert_allclose(Ke, Ke_ref, atol=1e-10)
    np.testing.assert_allclose(fe, fe_ref, atol=1e-10)


@pytest.mark.parametrize("ir", [2, 3])
def test_flw3i8e_volume(ir):
    _, fe = cfc.flw3i8e(EX, EY, EZ, [ir], D, 1.0)
    assert np.sum(fe) == pytest.approx(6.0)


def test_flw3i8s_points_with_ir_3():
    _, _, eci = cfc.flw3i8s(DX, DY, DZ, [3], D, np.zeros(8))
    np.testing.assert_allclose(eci, reference(DX, DY, DZ, 3, 0.0)[2], atol=1e-10)


@pytest.mark.parametrize("ir", [2, 3])
def test_flw3i8s_linear_temperature(ir):
    grad = np.array([1.0, -2.0, 0.5])
    ed = np.column_stack((DX, DY, DZ)) @ grad
    es, et, _ = cfc.flw3i8s(DX, DY, DZ, [ir], D, ed)
    np.testing.assert_allclose(et, np.tile(grad, (ir**3, 1)), atol=1e-10)
    np.testing.assert_allclose(es, np.tile(-D @ grad, (ir**3, 1)), atol=1e-10)
