"""apply_force_node puts the force on the dofs of the node."""

import numpy as np
import pytest

import calfem.core as cfc
import calfem.utils as cfu


@pytest.mark.parametrize("shape", [(6,), (6, 1)])
def test_one_direction(shape):
    dofs = cfc.create_dofs(3, 2)
    f = np.zeros(shape)
    cfu.apply_force_node(1, dofs, f, 10.0, 1)
    cfu.apply_force_node(2, dofs, f, 5.0, 2)
    cfu.apply_force_node(2, dofs, f, 5.0, 2)
    assert f.ravel().tolist() == [0, 0, 10, 0, 0, 10]


@pytest.mark.parametrize("shape", [(6,), (6, 1)])
def test_all_directions(shape):
    f = np.zeros(shape)
    cfu.apply_force_node(2, cfc.create_dofs(3, 2), f, 10.0)
    assert f.ravel().tolist() == [0, 0, 0, 0, 10, 10]


@pytest.mark.parametrize("dofs", [[1, 2, 3], np.array([1, 2, 3])])
def test_one_dof_per_node(dofs):
    f = np.zeros(3)
    cfu.applyforcenode(2, dofs, f, 10.0)
    assert f.tolist() == [0, 0, 10]


def test_same_dof_as_apply_bc_node():
    """A force and a boundary condition on a node use the same dof number"""
    dofs = cfc.create_dofs(4, 3)
    f = np.zeros(12)
    cfu.apply_force_node(3, dofs, f, 1.0, 3)
    bc, _ = cfu.apply_bc_node(3, dofs, [], [], 0.0, 3)
    assert (np.flatnonzero(f) + 1).tolist() == bc.tolist() == [12]
