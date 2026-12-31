# -*- coding: utf-8 -*-
"""
The closed formula in platre compared with the integrals it comes from.

plate_integrals follows the theory in the CALFEM manual step by step.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc

EX, EY = np.array([0.0, 3.0, 3.0, 0.0]), np.array([1.0, 1.0, 2.5, 2.5])
ISOTROPIC = cfc.hooke(1, 2.0, 0.3)
ORTHOTROPIC = np.array([[1.0, 0.4, 0.0], [0.4, 3.0, 0.0], [0.0, 0.0, 0.7]])


def plate_integrals(ex, ey, t, D, qz):
    """Ke and fe with 3x3 Gauss points, x and y measured from the middle."""
    a = (ex[2] - ex[0])/2
    b = (ey[2] - ey[0])/2

    # w, dw/dy and -dw/dx in each node, expressed in the coefficients alpha
    C = []
    for x, y in [(-a, -b), (a, -b), (a, b), (-a, b)]:
        C.append([1, x, y, x**2, x*y, y**2, x**3, x**2*y, x*y**2, y**3, x**3*y, x*y**3])
        C.append([0, 0, 1, 0, x, 2*y, 0, x**2, 2*x*y, 3*y**2, x**3, 3*x*y**2])
        C.append([0, -1, 0, -2*x, -y, 0, -3*x**2, -2*x*y, -y**2, 0, -3*x**2*y, -y**3])
    Cinv = np.linalg.inv(C)

    Ke = np.zeros((12, 12))
    fe = np.zeros((12, 1))
    points = [(-np.sqrt(3/5), 5/9), (0.0, 8/9), (np.sqrt(3/5), 5/9)]

    for xsi, wx in points:
        for eta, wy in points:
            x, y = a*xsi, b*eta
            dA = a*b*wx*wy
            N = np.array([[1, x, y, x**2, x*y, y**2, x**3, x**2*y, x*y**2, y**3, x**3*y, x*y**3]]) @ Cinv
            B = np.array([
                [0, 0, 0, 2, 0, 0, 6*x, 2*y,   0,   0,  6*x*y,      0],
                [0, 0, 0, 0, 0, 2,   0,   0, 2*x, 6*y,      0,  6*x*y],
                [0, 0, 0, 0, 2, 0,   0, 4*x, 4*y,   0, 6*x**2, 6*y**2]
            ]) @ Cinv
            Ke += B.T @ (t**3/12*D) @ B * dA
            fe += N.T * qz * dA

    return Ke, fe


@pytest.mark.parametrize("D", [ISOTROPIC, ORTHOTROPIC])
def test_closed_formula(D):
    Ke, fe = cfc.platre(EX, EY, [0.1], D, 0.7)
    Ke_ref, fe_ref = plate_integrals(EX, EY, 0.1, D, 0.7)
    np.testing.assert_allclose(Ke, Ke_ref, atol=1e-12*abs(Ke_ref).max())
    np.testing.assert_allclose(fe, fe_ref, atol=1e-12*abs(fe_ref).max())


@pytest.mark.parametrize("ex, ey", [
    (EX[[1, 2, 3, 0]], EY[[1, 2, 3, 0]]),      # Starts in the lower right corner
    (EX[[0, 3, 2, 1]], EY[[0, 3, 2, 1]]),      # Clockwise
    (EX[[1, 0, 3, 2]], EY[[1, 0, 3, 2]]),      # Clockwise from the lower right corner
    (EX + [0.0, 0.0, 0.5, 0.5], EY),           # Not a rectangle
])
def test_wrong_shape_or_node_order(ex, ey):
    with pytest.raises(ValueError, match="must be a rectangle"):
        cfc.platre(ex, ey, [0.1], ISOTROPIC)


def test_D_with_shear_coupling():
    D = ISOTROPIC.copy()
    D[0, 2] = D[2, 0] = 0.2
    with pytest.raises(ValueError, match="D13"):
        cfc.platre(EX, EY, [0.1], D)

    D[0, 2] = D[2, 0] = 1e-17    # Rounding, for example from a rotated D
    cfc.platre(EX, EY, [0.1], D)
