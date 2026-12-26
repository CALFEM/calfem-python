# -*- coding: utf-8 -*-
"""
Points along bars and beams (nep) in the section force functions.

Rounding used to give one point too many for some lengths, for example L=3.3
with nep=11, and the functions stopped with a reshape error.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.core as cfc

X, O = np.array([0.0, 3.3]), np.array([0.0, 0.0])

CASES = {
    "bar1s": (X, [2.0, 1.0], np.zeros(2)),
    "bar1ws": (X, [2.0, 1.0, 1.0], np.zeros(2)),
    "bar2s": (X, O, [2.0, 1.0], np.zeros(4)),
    "bar2gs": (X, O, [2.0, 1.0], np.zeros(4)),
    "bar3s": (X, O, O, [2.0, 1.0], np.zeros(6)),
    "beam1s": (X, [2.0, 1.0], np.zeros(4)),
    "beam1ws": (X, [2.0, 1.0, 1.0], np.zeros(4)),
    "beam2s": (X, O, [2.0, 1.0, 1.0], np.zeros(6)),
    "beam2ws": (X, O, [2.0, 1.0, 1.0, 1.0, 1.0], np.zeros(6)),
    "beam2gs": (X, O, [2.0, 1.0, 1.0], np.zeros(6), 0.1),
    "beam2gxs": (X, O, [2.0, 1.0, 1.0], np.zeros(6), 0.1),
    "beam2ts": (X, O, [2.0, 1.0, 1.0, 1.0, 0.8], np.zeros(6)),
    "beam3s": (X, O, O, np.array([0.0, 0.0, 1.0]), [2.0, 1.0, 1.0, 1.0, 1.0, 1.0], np.zeros(12)),
}


@pytest.mark.parametrize("name", CASES)
def test_points_along_element(name):
    *_, eci = getattr(cfc, name)(*CASES[name], nep=11)
    np.testing.assert_allclose(eci, np.linspace(0, 3.3, 11).reshape(11, 1))
