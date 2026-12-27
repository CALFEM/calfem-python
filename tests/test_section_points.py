# -*- coding: utf-8 -*-
"""
Evaluation points of the section force functions (bar*s, beam*s).

The points must be nep equally spaced values from 0 to L. They used to be built with
np.arange, which could return one point too many because of rounding, and in the 3D
functions they went past the end of the element.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

import numpy as np
import pytest
import calfem.core as cfc

E, G, A, I = 210e6, 81e6, 1e-2, 2e-4
AXIS = np.array([0.0, 0.0, 1.0])

# name: function of (L, nep) that returns es, edi, eci
FUNCTIONS = {
    "bar1s": lambda L, n: cfc.bar1s([0, L], [E, A], np.zeros(2), [1.0], n),
    "bar1ws": lambda L, n: cfc.bar1ws([0, L], [E, A, 1.0], np.zeros(2), [1.0], n),
    "bar2s": lambda L, n: cfc.bar2s([0, L], [0, 0], [E, A], np.zeros(4), [1.0], n),
    "bar3s": lambda L, n: cfc.bar3s([0, L], [0, 0], [0, 0], [E, A], np.zeros(6), [1.0], n),
    "beam1s": lambda L, n: cfc.beam1s([0, L], [E, I], np.zeros(4), [1.0], n),
    "beam1ws": lambda L, n: cfc.beam1ws([0, L], [E, I, 1.0], np.zeros(4), [1.0], n),
    "beam2s": lambda L, n: cfc.beam2s([0, L], [0, 0], [E, A, I], np.zeros(6), [0, 1.0], n),
    "beam2ws": lambda L, n: cfc.beam2ws([0, L], [0, 0], [E, A, I, 1.0, 1.0], np.zeros(6), [0, 1.0], n),
    "beam2ts": lambda L, n: cfc.beam2ts([0, L], [0, 0], [E, G, A, I, 5/6], np.zeros(6), [0, 1.0], n),
    "beam3s": lambda L, n: cfc.beam3s([0, L], [0, 0], [0, 0], AXIS, [E, G, A, I, I, I], np.zeros(12), [0, 1.0, 0, 0], n),
}


@pytest.mark.parametrize("name", FUNCTIONS)
@pytest.mark.parametrize("L, nep", [(6.0, 41), (4.25, 21), (3.5, 11), (7.5, 51), (5.0, 2), (1/3, 101)])
def test_points_go_from_0_to_L(name, L, nep):
    es, edi, eci = FUNCTIONS[name](L, nep)
    assert len(es) == len(edi) == len(eci) == nep
    assert np.allclose(np.ravel(eci), np.linspace(0, L, nep))


def test_beam3s_cantilever():
    """4 m cantilever, 10 kN at the tip: 40 kNm at the support and 0 at the tip"""
    L, P = 4.0, 10.0
    x, y, z, ep = [0, L], [0, 0], [0, 0], [E, G, A, I, I, I]
    K = cfc.beam3e(x, y, z, AXIS, ep)
    f = np.zeros((12, 1))
    f[8] = -P
    a, _ = cfc.solveq(K, f, np.arange(1, 7))
    es = cfc.beam3s(x, y, z, AXIS, ep, a.ravel())
    assert np.allclose(es[:, 4], [P*L, 0], atol=1e-6)
    es, edi, _ = cfc.beam3s(x, y, z, AXIS, ep, a.ravel(), None, 5)
    assert np.allclose(es[:, 4], P*np.linspace(L, 0, 5), atol=1e-6)
    assert np.isclose(edi[-1, 2], a[8, 0])


def test_bar3s_distributed_axial_load():
    """Bar fixed at one end with 3 kN/m along its 4 m: N goes from 12 to 0"""
    x, y, z, ep = [0, 4], [0, 0], [0, 0], [E, A]
    K, f = cfc.bar3e(x, y, z, ep, [3.0])
    a, _ = cfc.solveq(K, f, np.array([1, 2, 3, 5, 6]))
    assert np.allclose(np.ravel(cfc.bar3s(x, y, z, ep, a.ravel(), [3.0])), [12, 0], atol=1e-6)
