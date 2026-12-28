# -*- coding: utf-8 -*-
"""Tests of the assembly of element matrices and element loads, and of docs/docs/assembly.md."""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc
import calfem.utils as cfu

edof = np.array([[1, 2, 3], [3, 4, 5]])
Ke = np.array([[2.0, -1.0, 0.5], [-1.0, 3.0, -2.0], [0.5, -2.0, 4.0]])
fe = np.array([1.0, 2.0, 3.0])

K_expected = np.zeros((5, 5))
f_expected = np.array([1.0, 2.0, 4.0, 2.0, 3.0])

for dofs in edof:
    K_expected[np.ix_(dofs - 1, dofs - 1)] += Ke


@pytest.mark.parametrize("matrix", [sp.lil_matrix, sp.csr_matrix, sp.csc_matrix])
@pytest.mark.parametrize("f_shape", [(5, 1), (5,)])
@pytest.mark.parametrize("fe_shape", [(3, 1), (1, 3), (3,)])
@pytest.mark.parametrize("loop", [True, False])
def test_sparse_matrix_with_element_loads(matrix, f_shape, fe_shape, loop):
    K = matrix((5, 5))
    f = np.zeros(f_shape)

    if loop:
        for dofs in edof:
            K, f = cfc.assem(dofs, K, Ke, f, fe.reshape(fe_shape))
    else:
        K, f = cfc.assem(edof, K, Ke, f, fe.reshape(fe_shape))

    assert f.shape == f_shape
    np.testing.assert_allclose(f.ravel(), f_expected)
    np.testing.assert_allclose(K.toarray(), K_expected)


# ------------------------------------------------------- input and errors

@pytest.mark.parametrize("matrix", [np.array, np.ndarray.tolist, sp.lil_matrix, sp.csr_matrix,
                                    sp.csc_matrix, sp.coo_matrix, sp.dok_matrix])
def test_lists_and_types_of_matrices(matrix):
    K = matrix(np.zeros((5, 5)))
    f = [0.0]*5
    for dofs in edof.tolist():
        K, f = cfc.assem(dofs, K, Ke.tolist(), f, fe.tolist())
    np.testing.assert_allclose(K.toarray() if sp.issparse(K) else K, K_expected)
    np.testing.assert_allclose(f, f_expected)


@pytest.mark.parametrize("matrix", [np.array, sp.lil_matrix, sp.dok_matrix])
def test_the_matrix_is_changed(matrix):
    K, f = matrix(np.zeros((5, 5))), np.zeros((5, 1))
    result = cfc.assem(edof, K, Ke, f, fe)
    assert result[0] is K and result[1] is f
    assert abs(K).sum() > 0


@pytest.mark.parametrize("matrix", [np.array, sp.lil_matrix])
def test_dof_that_occurs_twice(matrix):
    """A quadrilateral with two corners in the same node, as a triangle."""
    K, f = cfc.assem([1, 2, 2], matrix(np.zeros((2, 2))), Ke, np.zeros((2, 1)), fe)
    K = K.toarray() if sp.issparse(K) else K
    np.testing.assert_allclose(K, [[2, -0.5], [-0.5, 3]])
    np.testing.assert_allclose(f, [[1], [5]])


def test_one_dof_and_no_elements():
    np.testing.assert_allclose(cfc.assem([2], np.zeros((2, 2)), 5.0), [[0, 0], [0, 5]])
    assert not cfc.assem(np.zeros((0, 3), dtype=int), np.zeros((4, 4)), Ke).any()


def test_complex_numbers():
    K = cfc.assem([1, 2, 3], np.zeros((3, 3), dtype=complex), 1j*Ke)
    np.testing.assert_allclose(K, 1j*Ke)


def test_load_without_element_load():
    f = np.ones((5, 1))
    assert cfc.assem(edof, np.zeros((5, 5)), Ke, f)[1] is f


@pytest.mark.parametrize("sparse", [False, True])
@pytest.mark.parametrize("change, message", [
    ({"edof": [0, 1, 2]}, "edof has dof 0, but the first dof is 1"),
    ({"edof": [4, 5, 6]}, "edof has dof 6, but K has only 5 rows"),
    ({"edof": [1.0, 2.0, 3.0]}, "edof must have integers"),
    ({"edof": [1, 2, 3, 4]}, r"Ke must have the shape \(4, 4\), since edof has 4 dofs"),
    ({"Ke": 5.0}, r"Ke must have the shape \(3, 3\)"),
    ({"Ke": Ke[:1]}, "Ke must"), ({"Ke": Ke[0]}, "Ke must"),
    ({"K": np.zeros((5, 5), dtype=int)}, r"K has integers.*np.zeros\(\(5, 5\)\)"),
    ({"K": np.zeros((5, 4))}, "K must be a square"),
    ({"f": None}, "f must be given"), ({"f": np.zeros((4, 1))}, "f must be a column with 5"),
    ({"f": np.zeros((1, 5))}, "f must be a column"),
    ({"f": np.zeros((5, 1), dtype=int)}, "f has integers"),
    ({"fe": 1.0}, "fe must have 3 numbers"), ({"fe": [1, 2, 3, 4]}, "fe must have 3 numbers"),
])
def test_mistakes(change, message, sparse):
    arguments = {"edof": edof, "K": np.zeros((5, 5)), "Ke": Ke, "f": np.zeros((5, 1)), "fe": fe}
    arguments.update(change)
    if sparse:
        arguments["K"] = sp.lil_matrix(arguments["K"])
    with pytest.raises(ValueError, match=message):
        cfc.assem(**arguments)

    # Nothing is added
    assert abs(arguments["K"]).sum() == 0
    assert arguments["f"] is None or not arguments["f"].any()


# ------------------------------------------------------- docs/docs/assembly.md

def test_code_in_the_page(monkeypatch):
    plt.close("all")
    page = (root_dir / "docs/docs/assembly.md").read_text(encoding="utf-8")
    code = re.findall(r"``` Python\n(.*?)```", page, re.DOTALL)
    model, one, loop, two_loops, system, slider, mesh = code
    shown = []
    monkeypatch.setattr(cfu, "_display", lambda text, html: shown.append(text))

    variables = {}
    exec(model + one, variables)
    assert "```\n%s\n```" % shown[0] in page

    exec(loop, variables)
    K = variables["K"]
    assert len(shown) == 4 and "[139]" in shown[3]
    exec(two_loops, variables)
    np.testing.assert_array_equal(variables["K"], K)

    exec(system, variables)
    assert "10^3 x f" in shown[4]
    assert variables["a"][5, 0] == pytest.approx(-0.0011523, rel=1e-4)      # as in exs_bar2.py

    exec(mesh, variables)
    assert [ax.get_title() for ax in plt.gcf().axes] == ["Element 8", "K after element 8"]
    plt.close("all")
