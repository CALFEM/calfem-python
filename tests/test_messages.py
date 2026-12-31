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


# ------------------------------------------------------- element functions

X2, Y2, Z2 = [0, 3], [0, 4], [0, 1]
X3, Y3 = [0, 1, 0], [0, 0, 1]
X4, Y4 = [0, 2, 2, 0], [0, 0, 1, 1]
BRICK = (X4*2, Y4*2, [0]*4 + [1]*4)
EO, EP3 = [0, 0, 1], [1]*6
D, I2 = cfc.hooke(1, 1, 0.3), np.eye(2)


@pytest.mark.parametrize("name, args, message", [
    # ep
    ("bar1e", (X2, [1]), "ep must have 2 values, E, A, but has 1$"),
    ("bar2e", (X2, Y2, 200e9), "ep must have 2 values, E, A, but has 1$"),
    ("beam2e", (X2, Y2, [1, 1]), "ep must have 3 values, E, A, I, but has 2"),
    ("beam2e", (X2, Y2, [1, 1, 1, 1]), "ep must have 3 values, E, A, I, but has 4"),
    ("beam2e", (X2, Y2, [1, [1, 2], 1]), "ep must have 3 numbers"),
    ("beam3s", (X2, Y2, Z2, EO, [1]*5, [0]*12), "ep must have 6 values, E, Gm, A, Iy, Iz, Kv, but has 5"),
    ("flw2i4e", (X4, Y4, [1], I2), "ep must have 2 values, t, ir, but has 1"),
    ("plante", (X3, Y3, [1], D), "ep must have 2 values, ptype, t, but has 1"),
    ("plani4e", (X4, Y4, [1, 1], D), "ep must have 3 values, ptype, t, ir, but has 2"),
    # coordinates
    ("bar1e", ([0, 1, 2], [1, 1]), "ex must have 2 values, x1, x2, but has 3"),
    ("bar2e", ([X2, X2, X2], Y2, [1, 1]), "ex must have 2 values.* has 6. Give one element at a time"),
    ("beam2e", (X2, [0], [1, 1, 1]), "ey must have 2 values, y1, y2, but has 1"),
    ("plante", (X4, Y4, [1, 1], D), "ex must have 3 values, x1, x2, x3, but has 4"),
    ("plani4e", (X3, Y3, [1, 1, 2], D), "ex must have 4 values, but has 3"),
    ("planqe", (X3, Y3, [1, 1], D), "ex must have 4 values, but has 3"),
    ("flw2qe", (X4, Y3, [1], I2), "ey must have 4 values, but has 3"),
    ("platre", (X3, Y3, [1], D), "ex must have 4 values"),
    ("soli8e", (X4, Y4, X4, [2], np.eye(6)), "ex must have 8 values, but has 4"),
    # D
    ("flw2te", (X3, Y3, [1], 1.7), r"D must have the shape \(2, 2\), but is one number"),
    ("flw2te", (X3, Y3, [1], D), r"D must have the shape \(2, 2\), but has the shape \(3, 3\)"),
    ("flw2ts", (X3, Y3, D, [0]*3), r"D must have the shape \(2, 2\)"),
    ("flw2i4e", (X4, Y4, [1, 2], D), r"D must have the shape \(2, 2\)"),
    ("flw3i8e", (*BRICK, [2], I2), r"D must have the shape \(3, 3\)"),
    ("plante", (X3, Y3, [1, 1], I2), r"D must have the shape \(3, 3\) or \(4, 4\) or \(6, 6\), but"),
    ("planqs", (X4, Y4, [1, 1], I2, [0]*8), r"D must have the shape \(3, 3\)"),
    ("platre", (X4, Y4, [1], np.eye(4)), r"D must have the shape \(3, 3\), but"),
    ("soli8e", (*BRICK, [2], D), r"D must have the shape \(6, 6\)"),
    # ed
    ("spring1s", (1, [1]), "ed must have 2 values, but has 1"),
    ("bar2s", (X2, Y2, [1, 1], [0]*6), "ed must have 4 values, but has 6"),
    ("beam2s", (X2, Y2, [1, 1, 1], [0]*4), "ed must have 6 values, but has 4"),
    ("beam2s", (X2, Y2, [1, 1, 1], np.zeros((3, 6))), "ed must have 6 values.* Give one element at a time"),
    ("beam2ds", (X2, Y2, [1]*4, [0]*6, [0]*6, [0]*4), "ea must have 6 values, or one row"),
    ("beam2ds", (X2, Y2, [1]*4, np.zeros((2, 6)), [0]*6, [0]*6), "the same number of rows, but have 2, 1 and 1"),
    ("flw2i4s", (X4, Y4, [1, 2], I2, [0]*3), "ed must have 4 values, or one row"),
    ("flw2i8s", (X4*2, Y4*2, [1, 2], I2, np.zeros((2, 4))), "ed must have 8 values, or one row"),
    ("flw2qs", (X4, Y4, [1], I2, [0]*3), "ed must have 4 values, but has 3"),
    ("plani4s", (X4, Y4, [1, 1, 2], D, [0]*4), "ed must have 8 values, but has 4"),
    ("planqs", (X4, Y4, [1, 1], D, [0]*6), "ed must have 8 values, but has 6"),
    ("soli8s", (*BRICK, [2], np.eye(6), [0]*8), "ed must have 24 values, but has 8"),
    # eq and QX
    ("beam2e", (X2, Y2, [1, 1, 1], 5), "eq must have 2 values, qX, qY, but has 1"),
    ("beam3e", (X2, Y2, Z2, EO, EP3, [1, 2, 3]), "eq must have 4 values, qX, qY, qZ, qW, but has 3"),
    ("plante", (X3, Y3, [1, 1], D, 5), "eq must have 2 values, bx, by, but has 1"),
    ("plani4e", (X4, Y4, [1, 1, 2], D, 5), "eq must have 2 values, but has 1"),
    ("bar2ge", (X2, Y2, [1, 1], [1, 2]), "QX must be one value"),
    # length and direction
    ("beam3e", (X2, Y2, Z2, [3, 4, 1], EP3), "eo must not be zero or parallel to the element"),
    ("beam3e", (X2, Y2, Z2, [0, 0, 0], EP3), "eo must not be zero"),
    ("beam3e", (X2, Y2, Z2, [0, 1], EP3), "eo must have 3 values, but has 2"),
])
def test_element_messages(name, args, message):
    with pytest.raises(ValueError, match=message):
        getattr(cfc, name)(*args)


@pytest.mark.parametrize("name, n_ep", [
    ("bar1e", 2), ("bar1we", 3), ("beam1e", 2), ("beam1we", 3), ("bar2e", 2), ("beam2e", 3),
    ("beam2we", 5), ("beam2te", 5), ("beam2de", 4), ("bar3e", 2)])
def test_elements_without_length(name, n_ep):
    dim = 1 if "1" in name else 2 if "2" in name else 3
    with pytest.raises(ValueError, match="The length of the element is zero"):
        getattr(cfc, name)(*[[2, 2]]*dim, [1]*n_ep)


def test_rows_and_columns_as_input():
    """A row from a matrix, and a column from a, can be used as they are."""
    expected = cfc.beam2s(X2, Y2, [1, 2, 3], [1, 2, 3, 4, 5, 6])
    column = np.array([[1], [2], [3], [4], [5], [6]])
    np.testing.assert_array_equal(cfc.beam2s([X2], [Y2], [[1, 2, 3]], column), expected)
    np.testing.assert_array_equal(cfc.beam2s([X2], [Y2], [[1, 2, 3]], column.T), expected)
    expected = cfc.flw2i4s(X4, Y4, [1, 2], I2, [1, 2, 3, 4])[0]
    np.testing.assert_array_equal(cfc.flw2i4s(X4, Y4, [1, 2], I2, column[:4])[0], expected)


# ------------------------------------------------------- the functions still work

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
