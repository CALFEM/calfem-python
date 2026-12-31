# -*- coding: utf-8 -*-
"""Tests of solveq and spsolveq when a dof is prescribed more than once."""

import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc
import calfem.utils as cfu

K_springs = np.array([[2.0, -2, 0], [-2, 4, -2], [0, -2, 2]])
f = np.zeros((3, 1))
solvers = pytest.mark.parametrize("solver, K", [(cfc.solveq, K_springs),
                                                (cfc.spsolveq, sp.csr_matrix(K_springs).tolil())])


@solvers
@pytest.mark.parametrize("bc, values", [
    ([1, 3], [0, 4]),
    ([3, 1], [4, 0]),
    ([1, 3, 3], [0, 4, 4]),
    ([3, 1, 3], [4, 0, 4]),
    ([1, 3, 3], [0, 7, 4]),         # the last value is used
    ([1, 3, 3], [[0], [4], [4]]),
])
def test_dof_given_several_times(solver, K, bc, values):
    a, r = solver(K, f, np.array(bc), np.array(values))
    np.testing.assert_allclose(np.asarray(a), [[0], [2], [4]], atol=1e-12)
    np.testing.assert_allclose(np.asarray(r), [[-4], [0], [4]], atol=1e-12)


@solvers
def test_apply_bc_node_twice(solver, K):
    dofs = np.array([[1], [2], [3]])
    bc, values = np.array([], int), np.array([])
    for node, value in [(0, 0.0), (2, 4.0), (2, 4.0)]:
        bc, values = cfu.apply_bc_node(node, dofs, bc, values, value)
    a, _ = solver(K, f, bc, values)
    np.testing.assert_allclose(np.asarray(a), [[0], [2], [4]], atol=1e-12)


@solvers
def test_wrong_number_of_values(solver, K):
    with pytest.raises(ValueError):
        solver(K, f, np.array([1, 3, 3]), np.array([0, 4]))
