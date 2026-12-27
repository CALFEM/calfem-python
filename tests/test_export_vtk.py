# -*- coding: utf-8 -*-
"""
Tests for export_vtk_stress in calfem.utils.
"""

import itertools
import sys
from pathlib import Path

# Add src directory to system path to use local calfem package
script_dir = Path(__file__).parent.parent
src_dir = script_dir / "src"
sys.path.insert(0, str(src_dir))

import numpy as np
import pytest

import calfem.utils as cfu

pytest.importorskip("pyvtk")

COORDS = np.array([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]], float)
TOPO = np.array([[1, 2, 5, 4], [2, 3, 6, 5]])

RESULTS = {
    "a": ("displacements", np.arange(12.0).reshape(-1, 1)),
    "el_scalar": ("scalar", [3.0, 4.0]),
    "el_vec1": ("principal1", [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]),
    "el_vec2": ("principal2", [[0.0, 1.0, 0.0], [0.0, 2.0, 0.0]]),
}


def test_writes_to_filename(tmp_path, monkeypatch):
    """The file was always named exm6.vtk"""
    monkeypatch.chdir(tmp_path)
    cfu.export_vtk_stress("result.vtk", COORDS, TOPO)
    assert [p.name for p in tmp_path.iterdir()] == ["result.vtk"]


@pytest.mark.parametrize(
    "names",
    [c for n in range(5) for c in itertools.combinations(RESULTS, n)],
    ids=lambda names: "-".join(names) or "mesh",
)
def test_all_results_are_written(tmp_path, names):
    """Several combinations gave an error or left out results"""
    path = tmp_path / "result.vtk"
    cfu.export_vtk_stress(
        str(path), COORDS, TOPO, **{name: RESULTS[name][1] for name in names})
    text = path.read_text()

    for name, (label, _) in RESULTS.items():
        assert (label + " " in text) == (name in names)


def test_file_content(tmp_path):
    path = tmp_path / "result.vtk"
    cfu.export_vtk_stress(str(path), COORDS, TOPO, a=RESULTS["a"][1])
    lines = path.read_text().splitlines()

    # Nodes start with 0 in the file
    start = lines.index("POLYGONS 2 10")
    assert lines[start + 1:start + 3] == ["4 0 1 4 3", "4 1 2 5 4"]

    start = next(i for i, x in enumerate(lines) if x.startswith("VECTORS"))
    assert [float(v) for v in lines[start + 1].split()] == [0, 1, 0]
    assert [float(v) for v in lines[start + 6].split()] == [10, 11, 0]
