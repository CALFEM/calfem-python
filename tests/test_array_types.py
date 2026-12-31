# -*- coding: utf-8 -*-
"""
Element functions return NumPy arrays, also when D is an np.matrix, and
calfem does not change NumPy.
"""

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc


X3, Y3 = np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0])
X4, Y4 = np.array([0.0, 2.0, 2.0, 0.0]), np.array([0.0, 0.0, 1.0, 1.0])
X8 = np.array([0.0, 2.0, 2.0, 0.0, 1.0, 2.0, 1.0, 0.0])
Y8 = np.array([0.0, 0.0, 1.0, 1.0, 0.0, 0.5, 1.0, 0.5])
BRICK = (np.tile(X4, 2), np.tile(Y4, 2), np.repeat([0.0, 1.0], 4))

K2, K3 = np.diag([2.0, 3.0]), np.diag([2.0, 3.0, 4.0])
D1, D4 = cfc.hooke(1, 210.0, 0.3), cfc.hooke(4, 210.0, 0.3)

STIFFNESS = [
    ("flw2te", (X3, Y3, [1.0]), K2, 5.0),
    ("flw2qe", (X4, Y4, [1.0]), K2, 5.0),
    ("flw2i4e", (X4, Y4, [1.0, 2]), K2, 5.0),
    ("flw2i8e", (X8, Y8, [1.0, 2]), K2, 5.0),
    ("flw3i8e", (*BRICK, [2]), K3, 5.0),
    ("plante", (X3, Y3, [1, 1.0]), D1, [5.0, 6.0]),
    ("planqe", (X4, Y4, [1, 1.0]), D1, [5.0, 6.0]),
    ("plani4e", (X4, Y4, [1, 1.0, 2]), D1, [5.0, 6.0]),
    ("platre", (X4, Y4, [0.1]), D1, 5.0),
    ("soli8e", (*BRICK, [2]), D4, [1.0, 2.0, 3.0]),
]


@pytest.mark.parametrize("ptype", [1, 2, 3, 4])
def test_hooke_returns_array(ptype):
    assert type(cfc.hooke(ptype, 210.0, 0.3)) is np.ndarray


@pytest.mark.parametrize("dtype", [np.array, np.matrix])
@pytest.mark.parametrize("name, args, D, eq", STIFFNESS)
def test_stiffness_functions_return_arrays(name, args, D, eq, dtype):
    Ke, fe = getattr(cfc, name)(*args, dtype(D), eq)
    assert type(Ke) is np.ndarray and type(fe) is np.ndarray
    np.testing.assert_allclose(Ke, Ke.T, atol=1e-9*np.abs(Ke).max())


@pytest.mark.parametrize("name, args, D, eq", STIFFNESS)
def test_only_stiffness_without_load(name, args, D, eq):
    Ke = getattr(cfc, name)(*args, D)
    assert type(Ke) is np.ndarray
    np.testing.assert_array_equal(Ke, getattr(cfc, name)(*args, D, eq)[0])


def test_soli8s_returns_stress_first():
    ed = np.random.default_rng(1).random(24)
    es, et, _ = cfc.soli8s(*BRICK, [2], D4, ed)
    np.testing.assert_allclose(es, et @ D4.T)


@pytest.mark.parametrize("eq", [5.0, [5.0], np.array([5.0]), np.array([[5.0]])])
@pytest.mark.parametrize("name", ["flw2te", "platre"])
def test_load_as_number_list_or_array(name, eq):
    args, D = {n: (a, d) for n, a, d, _ in STIFFNESS}[name]
    _, fe = getattr(cfc, name)(*args, D, eq)
    n = len(fe)
    assert fe.shape == (n, 1)
    # Total load is q*volume in flw2te and q*area in platre
    total = fe.sum() if name == "flw2te" else fe[::3].sum()
    np.testing.assert_allclose(total, 5.0*(0.5 if name == "flw2te" else 2.0))


@pytest.mark.parametrize("name", ["flw2te", "flw2qe"])
def test_zero_load_returns_load_vector(name):
    args, D = {n: (a, d) for n, a, d, _ in STIFFNESS}[name]
    _, fe = getattr(cfc, name)(*args, D, 0.0)
    np.testing.assert_array_equal(fe, np.zeros((len(args[0]), 1)))


def test_import_does_not_change_numpy():
    code = ("import numpy as np; m, a = np.matrix, np.asmatrix; "
            "import calfem.core, calfem.utils, calfem.vis_mpl; "
            "assert np.matrix is m and np.asmatrix is a; "
            "assert not hasattr(np, 'mat') or np.__version__ < '2'")
    subprocess.run([sys.executable, "-W", "ignore", "-c", code], check=True,
                   cwd=src_dir)
