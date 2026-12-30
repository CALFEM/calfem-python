# -*- coding: utf-8 -*-
"""
Test the numbers of points, curves, surfaces and volumes that are given no ID.
"""

import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import pytest

import calfem.geometry as cfg

ADD = {
    "points": lambda g, ID=None: g.point([0, 0], ID=ID),
    "curves": lambda g, ID=None: g.spline([0, 1], ID=ID),
    "surfaces": lambda g, ID=None: g.surface([0, 1, 2], ID=ID),
    "volumes": lambda g, ID=None: g.volume([0, 1, 2, 3], ID=ID),
}


@pytest.mark.parametrize("name", list(ADD))
@pytest.mark.parametrize("given, expected", [
    ([None, None, None], [0, 1, 2]),
    ([0, None, None], [0, 1, 2]),       # no number is free between the others
    ([1, None, None], [1, 0, 2]),
    ([0, 5, None, None], [0, 5, 1, 2]),
    ([None, 1, None], [0, 1, 2]),
])
def test_numbers(name, given, expected):
    g = cfg.Geometry()
    for ID in given:
        ADD[name](g, ID)
    assert list(getattr(g, name)) == expected
