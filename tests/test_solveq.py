# -*- coding: utf-8 -*-
"""Tests of solveq and spsolveq: the result, the messages, and structures that can move."""

import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import numpy as np
import pytest
import scipy.sparse as sp

import calfem.core as cfc

LinAlgError = np.linalg.LinAlgError


def springs(stiffness):
    K = np.zeros((len(stiffness) + 1,)*2)
    for i, k in enumerate(stiffness):
        cfc.assem(np.array([i + 1, i + 2]), K, cfc.spring1e(k))
    return K


def plate(nx, ny, height=0.3, ptype=1, ir=2, v=0.3):
    """Rectangle with sides of 1 and height. The nodes are numbered along x."""
    n = nx + 1
    dx, dy = 1/nx, height/ny
    D = cfc.hooke(ptype, 210e9, v)
    Ke = cfc.plani4e([0, dx, dx, 0], [0, 0, dy, dy], [ptype, 0.01, ir], D)
    first = np.array([j*n + i for j in range(ny) for i in range(nx)])
    nodes = first[:, None] + [0, 1, n + 1, n]
    dofs = np.stack([2*nodes, 2*nodes + 1], axis=2).reshape(len(first), 8)
    rows, cols = np.repeat(dofs, 8, axis=1), np.tile(dofs, (1, 8))
    size = 2*n*(ny + 1)
    return sp.csr_matrix((np.tile(Ke.ravel(), len(first)), (rows.ravel(), cols.ravel())), (size, size))


def left(nx, ny):
    return [2*j*(nx + 1) + k for j in range(ny + 1) for k in (1, 2)]


def beam(n, ep=(210e9, 1e-2, 1e-5)):
    K = sp.lil_matrix((3*n + 3, 3*n + 3))
    Ke = cfc.beam2e([0, 10/n], [0, 0], ep)
    for i in range(n):
        K[3*i:3*i + 6, 3*i:3*i + 6] += Ke
    return K


def truss_square(diagonal):
    c, s = np.cos(0.3), np.sin(0.3)
    x, y = np.array([[c, -s], [s, c]]) @ [[0, 2, 2, 0], [0, 0, 2, 2]]
    K = np.zeros((8, 8))
    for i, j in [(0, 1), (1, 2), (2, 3), (3, 0)] + [(0, 2)]*diagonal:
        dofs = np.array([2*i + 1, 2*i + 2, 2*j + 1, 2*j + 2])
        cfc.assem(dofs, K, cfc.bar2e(x[[i, j]], y[[i, j]], [210e9, 1e-3]))
    return K


def penalty():
    K = springs([1.0]*4)
    K[0, 0] += 1e15
    return K


def solve(K, bc, sparse, **options):
    f = np.zeros((K.shape[0], 1))
    f[-1] = 1000
    if sparse:
        return cfc.spsolveq(sp.csr_matrix(K), f, bc, **options)
    return cfc.solveq(K.toarray() if sp.issparse(K) else K, f, bc, **options)


both = pytest.mark.parametrize("sparse", [False, True])

# ------------------------------------------------------- the result

K4 = springs([1000.0]*3)
f4 = np.array([[0.0], [0], [0], [10]])


@both
@pytest.mark.parametrize("check", [True, False])
@pytest.mark.parametrize("bc", [[1], np.array([1]), np.array([[1]]), np.array([1.0]), (1,)])
@pytest.mark.parametrize("f", [f4, f4.ravel(), f4.ravel().tolist(), f4.astype(int)])
def test_input_types(sparse, check, bc, f):
    solver, K = (cfc.spsolveq, sp.lil_matrix(K4)) if sparse else (cfc.solveq, K4)
    a, r = solver(K, f, bc, check=check)
    assert type(a) is np.ndarray and type(r) is np.ndarray
    np.testing.assert_allclose(a, [[0], [0.01], [0.02], [0.03]])
    np.testing.assert_allclose(r, [[-10], [0], [0], [0]], atol=1e-10)


@both
@pytest.mark.parametrize("check", [True, False])
def test_prescribed_values(sparse, check):
    a, r = solve(springs([2.0, 2.0]), [3, 1], sparse, bcVal=[4, 1], check=check)
    np.testing.assert_allclose(a, [[1], [2.5], [4]])
    np.testing.assert_allclose(r, [[-3], [0], [3 - 1000]], atol=1e-12)


@both
def test_same_dof_twice_with_the_same_value(sparse):
    a, r = solve(springs([2.0, 2.0]), [1, 3, 3], sparse, bcVal=[0, 4, 4])
    np.testing.assert_allclose(a, [[0], [2], [4]])


@both
@pytest.mark.parametrize("check", [True, False])
def test_all_dofs_prescribed(sparse, check):
    a, r = solve(K4, [1, 2, 3, 4], sparse, check=check)
    np.testing.assert_allclose(a, np.zeros((4, 1)))
    np.testing.assert_allclose(r, [[0], [0], [0], [-1000]])


def test_without_prescribed_dofs():
    K = K4 + np.eye(4)
    np.testing.assert_allclose(K @ cfc.solveq(K, f4), f4, atol=1e-10)
    with pytest.raises(LinAlgError, match="4 of 4 free dofs can move"):
        cfc.solveq(K4, f4)


# ------------------------------------------------------- messages

@both
@pytest.mark.parametrize("change, message", [
    (dict(bc=[0]), "bcPrescr has dof 0, but the first dof is 1"),
    (dict(bc=[5]), "bcPrescr has dof 5, but K has only 4 rows"),
    (dict(bc=[1.5]), "bcPrescr must have dof numbers"),
    (dict(bc=["left"]), "bcPrescr must have dof numbers"),
    (dict(bc=[[1, 0], [4, 0]]), "The values are given in bcVal"),
    (dict(bc=[1, 4, 1], bcVal=[0, 0, 0.5]), "bcPrescr has dof 1 twice, with the values 0 and 0.5"),
    (dict(bc=[1, 4], bcVal=[1.0]), "bcVal must have one value for each dof in bcPrescr, 2, but has 1"),
    (dict(bcVal=[np.nan]), "bcVal has values that are not numbers"),
    (dict(f=np.zeros((5, 1))), r"f must be a column with 4 rows, as K, but has the shape \(5, 1\)"),
    (dict(f=f4.T), "f must be a column"),
    (dict(f=f4*np.nan), "f has values that are not numbers .* dof 1"),
    (dict(K=np.ones((4, 3))), "K must be a square matrix"),
    (dict(K=np.diag([1, 1, np.nan, 1])), "K has values that are not numbers .* dof 3"),
])
def test_messages(sparse, change, message):
    data = dict(K=K4, f=f4, bc=[1], bcVal=None)
    data.update(change)
    K = sp.csr_matrix(data["K"]) if sparse else data["K"]
    with pytest.raises(ValueError, match=message):
        (cfc.spsolveq if sparse else cfc.solveq)(K, data["f"], data["bc"], data["bcVal"], check=False)


def test_the_other_solver():
    with pytest.raises(ValueError, match="Use spsolveq"):
        cfc.solveq(sp.csr_matrix(K4), f4, [1])
    with pytest.raises(ValueError, match="Use solveq"):
        cfc.spsolveq(K4, f4, [1])


# ------------------------------------------------------- structures that can move

HELD = {
    "plate": lambda: (plate(20, 6), left(20, 6)),
    "plate, three dofs": lambda: (plate(20, 6), [1, 2, 2*21*6 + 1]),
    "slender plate": lambda: (plate(200, 2, height=0.001), left(200, 2)),
    "almost incompressible": lambda: (plate(20, 6, ptype=2, v=0.4999999), left(20, 6)),
    "cantilever, 1": lambda: (beam(1), [1, 2, 3]),
    "cantilever, 100": lambda: (beam(100), [1, 2, 3]),
    "cantilever, 500": lambda: (beam(500), [1, 2, 3]),
    "thin cantilever": lambda: (beam(100, (210e9, 1, 1e-9)), [1, 2, 3]),
    "different springs": lambda: (springs([1, 1e12]*5), [1]),
    "stiff spring first": lambda: (springs([1e12, 1, 1, 1]), [1]),
    "penalty": lambda: (penalty(), []),
    "truss": lambda: (truss_square(True), [1, 2, 4]),
}

CAN_MOVE = {
    "plate rotates": lambda: (plate(20, 6), [1, 2], "of 292 free"),
    "plate moves in y": lambda: (plate(20, 6), [1, 2*21*6 + 1], "147 of 292 .* dofs 2, 4, 6, 8"),
    "plate, nothing prescribed": lambda: (plate(20, 6), [], "294 of 294"),
    "hourglass": lambda: (plate(20, 6, ir=1), [1, 2, 2*21*6 + 1], "can move"),
    "beam rotates": lambda: (beam(100), [1, 2], "can move"),
    "beam moves in x": lambda: (beam(10), [2, 32], "11 of 31 .* dofs 1, 4, 7, 10"),
    "different springs": lambda: (springs([1, 1e12]*5), [], "11 of 11"),
    "truss": lambda: (truss_square(False), [1, 2, 4], "4 of 5 .* dofs 5, 6, 7, 8"),
    "loose dof": lambda: (np.pad(K4, (0, 1)), [1], "Dof 5 has no stiffness.* uses it"),
    "loose dofs": lambda: (np.pad(K4, (0, 5)), [1], r"Dofs 5, 6, 7, 8, \.\.\. have no stiffness"),
}


@both
@pytest.mark.parametrize("name", HELD)
def test_held(sparse, name):
    K, bc = HELD[name]()
    a, _ = solve(K, bc, sparse)
    assert np.isfinite(a).all()


@both
@pytest.mark.parametrize("name", CAN_MOVE)
def test_can_move(sparse, name):
    K, bc, message = CAN_MOVE[name]()
    with pytest.raises(LinAlgError, match=message):
        solve(K, bc, sparse)


def test_check_can_be_skipped():
    a, _ = solve(plate(20, 6), [1, 2], True, check=False)
    assert a.shape == (294, 1)
