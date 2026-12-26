# -*- coding: utf-8 -*-
"""
Compare the element functions with MATLAB CALFEM. The values in
matlab_reference.json are created by gen_matlab_reference.py.
"""

import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pytest

tests_dir = Path(__file__).parent
sys.path.insert(0, str(tests_dir.parent / "src"))

import calfem.core as cfc

CASES = json.loads((tests_dir / "matlab_reference.json").read_text())["cases"]


@pytest.mark.parametrize(
    "case", CASES, ids=["%s-%d" % (c["func"], i) for i, c in enumerate(CASES)])
def test_same_as_matlab(case):
    result = getattr(cfc, case["func"])(*case["args"])
    if not isinstance(result, tuple):
        result = (result,)
    assert len(result) == len(case["result"])

    if case["func"] == "flw3i8s":
        # flw3i8s.m has x instead of z in the last column of eci. The z values
        # are tested in test_flw3i8.py
        es, et, eci = result
        result = es, et, eci[:, :2]
        case = {**case, "result": [*case["result"][:2],
                                   np.array(case["result"][2])[:, :2]]}

    for value, expected in zip(result, case["result"]):
        expected = np.array(expected)
        if expected.size == 1:
            # Numbers, such as QX, are 1x1 matrices in MATLAB
            expected = expected.reshape(np.shape(value))
        if case["func"] == "plantf":
            # A row in MATLAB, a column like fe in Python
            expected = expected.T
        assert np.shape(value) == expected.shape
        np.testing.assert_allclose(value, expected, rtol=0,
                                   atol=1e-10*np.abs(expected).max() + 1e-14)


def test_all_element_functions_have_a_case():
    names = {name for name, func in inspect.getmembers(cfc, inspect.isfunction)
             if func.__module__ == cfc.__name__
             and not name.startswith("_") and name.endswith(("e", "s", "plantf"))
             and list(inspect.signature(func).parameters)[:1] in (["ex"], ["ep"])}
    assert len(names) == 50
    assert names <= {case["func"] for case in CASES}


def test_beam3_makes_eo_perpendicular():
    """MATLAB CALFEM requires a perpendicular eo, Python corrects it."""
    case = next(c for c in CASES if c["func"] == "beam3e")
    ex, ey, ez, eo, ep = case["args"]
    along = np.array([ex[1] - ex[0], ey[1] - ey[0], ez[1] - ez[0]])
    assert np.dot(eo, along) == pytest.approx(0)
    Ke = cfc.beam3e(ex, ey, ez, np.array(eo) + 0.3*along, ep)
    np.testing.assert_allclose(Ke, np.array(case["result"][0]), atol=1e-12)
