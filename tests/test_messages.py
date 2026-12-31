# -*- coding: utf-8 -*-
"""Common mistakes must give a message that names what is wrong. solveq is in test_solveq.py."""

import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc

K = np.array([[2.0, -2, 0], [-2, 4, -2], [0, -2, 2]])
M = np.eye(3)
f = np.array([[1.0], [2], [3]])
a = np.array([[0.0], [0.1], [0.3]])
coords = np.array([[0.0, 0], [2, 0], [2, 1]])
dofs = np.array([[1, 2], [3, 4], [5, 6]])


@pytest.mark.parametrize("function, args, message", [
    # extract_ed
    (cfc.extract_ed, ([[0, 1]], a), "edof has dof 0, but the first dof is 1"),
    (cfc.extract_ed, ([[3, 4]], a), "edof has dof 4, but a has only 3 values"),
    (cfc.extract_ed, ([[1.0, 2.0]], a), "edof must have integers"),
    (cfc.extract_ed, ([[1, 2]], (a, a)), r"a must be a column .* shape \(2, 3, 1\)"),
    (cfc.extract_ed, ([[1, 2]], a.T), r"a must be a column .* shape \(1, 3\)"),
    # coordxtr
    (cfc.coordxtr, ([[1, 2, 3, 4], [3, 4, 7, 8]], coords, dofs),
     r"Element 2 in edof \(row 1\) has the dofs 7, 8, which are not a node in dofs"),
    (cfc.coordxtr, ([[1, 4]], coords, [[1], [2], [3]]), r"Element 1 .* has dof 4, which is not in dofs"),
    (cfc.coordxtr, ([[1, 2, 3]], coords, dofs), "edof has 3 dofs for each element, but dofs has 2 .* nen"),
    (cfc.coordxtr, ([[1, 2, 3, 4]], coords, dofs, 3), "nen is 3, which does not agree"),
    (cfc.coordxtr, ([[1, 2, 3, 4]], coords, dofs, 1), "nen is 1, which does not agree"),
    (cfc.coordxtr, ([[1, 2, 3, 4]], coords[:2], dofs), "dofs must have one row for each node"),
    (cfc.coordxtr, ([[1, 2, 3, 4]], coords[0], dofs), "coords must have one row for each node"),
    # eigen
    (cfc.eigen, (K, M, [0]), "b has dof 0, but the first dof is 1"),
    (cfc.eigen, (K, M, [4]), "b has dof 4, but K has only 3 rows"),
    (cfc.eigen, (K, M, [[1, 0], [2, 0]]), "b must be a list of dofs"),
    (cfc.eigen, (K, np.eye(2)), "M must have 3 rows, as K, but has 2"),
    (cfc.eigen, (K[:2], M), "K must be a square matrix"),
    (cfc.eigen, (sp.csr_matrix(K), M), r"K is a sparse matrix. Use K.toarray\(\)"),
    # statcon
    (cfc.statcon, (K, f, [0]), "cd has dof 0, but the first dof is 1"),
    (cfc.statcon, (K, f, [4]), "cd has dof 4, but K has only 3 rows"),
    (cfc.statcon, (K, f[:2], [2]), "f must be a column with 3 rows"),
    (cfc.statcon, (sp.csr_matrix(K), f, [2]), "K is a sparse matrix"),
    # hooke
    (cfc.hooke, (1, 210e9, 30), "v must be larger than -1 and not larger than 0.5, but is 30"),
    (cfc.hooke, (1, 210e9, -1), "v must be larger than -1"),
    (cfc.hooke, (2, 210e9, 0.5), "v must be smaller than 0.5, except in plane stress"),
])
def test_messages(function, args, message):
    with pytest.raises(ValueError, match=message):
        function(*args)


@pytest.mark.parametrize("values", [a, a.ravel(), a.tolist(), a.ravel().tolist()])
def test_extract_ed(values):
    np.testing.assert_array_equal(cfc.extract_ed([[1, 2], [3, 2]], values), [[0, 0.1], [0.3, 0.1]])
    np.testing.assert_array_equal(cfc.extract_ed([3, 1], values), [0.3, 0])


def test_extract_ed_returns_a_copy_with_decimals():
    values = np.array([1, 2, 3])
    ed = cfc.extract_ed([1, 2], values)
    ed[0] = 0.5
    assert ed[0] == 0.5 and values[0] == 1


def test_coordxtr():
    for edof in ([[1, 2, 5, 6]], [1, 2, 5, 6]):
        ex, ey = cfc.coordxtr(edof, coords.tolist(), dofs.tolist())
        np.testing.assert_array_equal(ex, [[0, 2]])
        np.testing.assert_array_equal(ey, [[0, 1]])


def test_coordxtr_with_bars_in_a_model_with_beams(capsys):
    beam_dofs = np.arange(1, 10).reshape(3, 3)
    ex, ey = cfc.coordxtr([[1, 2, 7, 8]], coords, beam_dofs, 2)
    np.testing.assert_array_equal(ex, [[0, 2]])
    np.testing.assert_array_equal(ey, [[0, 1]])
    assert capsys.readouterr().out == ""


@pytest.mark.parametrize("b", [[1], (1,), np.array([1]), np.array([[1]]), [1.0]])
def test_eigen_and_statcon_with_types_of_dofs(b):
    L, X = cfc.eigen(K, M, b)
    np.testing.assert_allclose(L, np.linalg.eigvalsh(K[1:, 1:]))
    np.testing.assert_array_equal(X[0], [0, 0])

    K1, f1 = cfc.statcon(K.tolist(), f, b)
    np.testing.assert_allclose(K1, K[1:, 1:] - K[1:, :1] @ K[:1, 1:]/2)
    assert f1.shape == (2, 1)
