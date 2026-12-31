# -*- coding: utf-8 -*-
"""
Run the examples in the docstrings of calfem.core, calfem.check, calfem.structured,
calfem.vis_mpl and calfem.widgets.

The output must be the same as in the docstring, except for spaces. Print arrays
instead of numbers, which NumPy 1 and 2 write differently.
"""

import doctest
import importlib.util
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

src_dir = Path(__file__).parent.parent / "src"
sys.path.insert(0, str(src_dir))

import calfem.check as cfck
import calfem.core as cfc
import calfem.structured as cfst
import calfem.utils as cfu
import calfem.vis_mpl as cfv

# These examples use variables that they do not define
NOT_TESTED = ["calfem.utils.apply_bc_node", "calfem.utils.apply_force_node",
              "calfem.utils.apply_force_3d"]

MODULES = [cfc, cfck, cfst, cfu, cfv]
if importlib.util.find_spec("anywidget"):
    import calfem.widgets as cfw
    MODULES.append(cfw)

EXAMPLES = {test.name: test for module in MODULES
            for test in doctest.DocTestFinder().find(module, module.__name__)
            if test.examples and test.name not in NOT_TESTED}


@pytest.mark.parametrize("name", EXAMPLES)
def test_docstring_example(name):
    output = []
    runner = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE)
    runner.run(EXAMPLES[name], out=output.append)
    plt.close("all")
    assert runner.failures == 0, "".join(output)
