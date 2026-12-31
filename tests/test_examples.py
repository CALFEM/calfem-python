# -*- coding: utf-8 -*-
"""
Run examples and compare their printed numeric output with stored reference
values in example_outputs.py.

Regenerate the reference values with tests/gen_example_outputs.py after an
intended change in the output of an example.
"""

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

tests_dir = Path(__file__).parent
root_dir = tests_dir.parent
src_dir = root_dir / "src"
sys.path.insert(0, str(src_dir))
sys.path.insert(0, str(tests_dir))

import example_outputs as eo

# Gmsh can number the elements differently on different systems. For these
# examples the rows of the element table are compared without regard to order.
# The value is the number of columns in the table.
ELEMENT_TABLES = {"exm_stress_2d_materials.py": 3}


def extract_numeric_values(output_text):
    """Extract numeric values from output text using regex."""
    pattern = r'[-+]?\d*\.\d+(?:[eE][-+]?\d+)?'
    return [float(x) for x in re.findall(pattern, output_text)]


def run_example(example):
    """Run an example with the local calfem package and non-blocking plots."""
    env = os.environ.copy()
    env["CFV_NO_BLOCK"] = "YES"
    env["MPLBACKEND"] = "Agg"
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [str(src_dir), env.get("PYTHONPATH")]))

    return subprocess.run(
        [sys.executable, str(Path("examples") / example)],
        cwd=root_dir,
        env=env,
        capture_output=True,
        text=True,
        timeout=300,
    )


def order_rows_as(actual, expected, columns, rtol, atol):
    """Pair each expected row with an equal, unused actual row.

    Rows without an equal row are left for the comparison to report.
    """
    actual = np.reshape(actual, (-1, columns))
    expected = np.reshape(expected, (-1, columns))
    unused = list(range(len(actual)))
    order = np.full(len(expected), -1)

    for i, row in enumerate(expected):
        equal = np.isclose(actual[unused], row, rtol=rtol, atol=atol).all(axis=1)
        if equal.any():
            order[i] = unused.pop(int(np.argmax(equal)))

    order[order == -1] = unused
    return actual[order].ravel()


@pytest.mark.parametrize("example", sorted(eo.examples))
def test_example_output(example):
    proc = run_example(example)

    assert proc.returncode == 0, f"Example {example} failed with output: {proc.stderr}"

    actual_values = extract_numeric_values(proc.stdout)
    expected_values = eo.examples[example]

    assert len(actual_values) == len(expected_values), \
        f"Expected {len(expected_values)} values, got {len(actual_values)}"

    if example in ELEMENT_TABLES:
        actual_values = order_rows_as(actual_values, expected_values,
                                      ELEMENT_TABLES[example], rtol=1e-5, atol=1e-8)

    np.testing.assert_allclose(actual_values, expected_values, rtol=1e-5, atol=1e-8)


def test_order_rows_as():
    expected = np.arange(12.0) + 1.0
    swapped = expected.reshape(-1, 3)[[0, 2, 1, 3]].ravel()
    np.testing.assert_array_equal(order_rows_as(swapped, expected, 3, 1e-5, 1e-8), expected)

    # A wrong value is still found
    swapped[4] += 0.1
    assert not np.allclose(order_rows_as(swapped, expected, 3, 1e-5, 1e-8), expected)
