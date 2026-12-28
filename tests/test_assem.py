# -*- coding: utf-8 -*-
"""Tests of the assembly of element matrices and element loads."""

import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc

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
