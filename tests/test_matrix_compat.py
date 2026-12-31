# -*- coding: utf-8 -*-
"""CALFEM must not change np.matrix, which SciPy and scripts use."""

import subprocess
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc
import calfem.matrix_compat as npm

K = np.array([[2.0, -2], [-2, 4]])


def test_numpy_is_not_changed():
    code = ("import numpy as np; before = np.matrix, np.asmatrix; import calfem.core, calfem.core_compat, "
            "calfem.utils; assert before == (np.matrix, np.asmatrix)")
    subprocess.run([sys.executable, "-c", code], check=True, cwd=root_dir / "src")


def test_sparse_matrices():
    np.testing.assert_array_equal(sp.lil_matrix(K).toarray(), K)
    np.testing.assert_array_equal(np.asarray(sp.csr_matrix(K).todense()), K)
    np.testing.assert_array_equal(np.asarray(sp.csr_matrix(K).sum(axis=0)).ravel(), [0, 2])


def test_np_mat_for_old_scripts():
    assert isinstance(np.mat([[1, 2]]), np.matrix)


@pytest.mark.parametrize("matrix", [np.matrix, npm.matrix])
def test_matrices_as_input(matrix):
    ex, ey = [0, 2, 0], [0, 0, 1]
    D = matrix(cfc.hooke(1, 210e9, 0.3))
    Ke = cfc.plante(ex, ey, [1, 0.1], np.asarray(D))
    np.testing.assert_allclose(np.asarray(cfc.plante(ex, ey, [1, 0.1], D)), np.asarray(Ke))
    D = matrix([[2, 0], [0, 2]])
    np.testing.assert_allclose(np.asarray(cfc.flw2te(ex, ey, [1], D)),
                               np.asarray(cfc.flw2te(ex, ey, [1], np.asarray(D))))


def test_products_of_the_two_types():
    A, B = np.matrix(K), npm.matrix(K)
    for product in (A*B, B*A, B*B):
        np.testing.assert_allclose(np.asarray(product), K @ K)


@pytest.mark.parametrize("name, args", [
    ("bar2e", ([0., 3], [0., 4], [2, 3])),
    ("beam2e", ([0., 3], [0., 4], [2, 3, 4], [1, 2])),
    ("flw2i4e", (np.array([0, 2, 2.2, 0]), np.array([0, .1, 1, 1]), [1, 2], np.eye(2), 2.0)),
    ("plani4e", (np.array([0, 2, 2.2, 0]), np.array([0, .1, 1, 1]), [1, .1, 2], cfc.hooke(1, 200, 0.3), [1, 2])),
])
def test_core_compat(name, args):
    import calfem.core_compat as compat
    args = [np.asarray(a) if np.ndim(a) == 2 else a for a in args]
    actual, expected = getattr(compat, name)(*args), getattr(cfc, name)(*args)
    if not isinstance(expected, tuple):
        actual, expected = [actual], [expected]
    for i, j in zip(actual, expected):
        np.testing.assert_allclose(np.asarray(i), np.asarray(j), atol=1e-12)
