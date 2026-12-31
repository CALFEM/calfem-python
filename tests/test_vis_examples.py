# -*- coding: utf-8 -*-
"""
Run the examples for calfem.vis_mpl with calfem.vis_plotly instead, without any other change.
"""

import runpy
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
examples_dir = root_dir / "examples"
sys.path.insert(0, str(root_dir / "src"))

import matplotlib
matplotlib.use("Agg")
import pytest

pytest.importorskip("plotly")
pytest.importorskip("gmsh")

import calfem
import calfem.vis_mpl
import calfem.vis_plotly as cfv_plotly

NOT_RUN = {
    "example1.py": "uses show_and_wait_mpl",
    "exe_stress_2d_editor.py": "opens the geometry editor",
    "exm_qt_app.py": "uses Matplotlib in a Qt window",
    "exm_export_paraview.py": "writes files",
    "exm_stress_2d_export.py": "writes files",
    "exm_stress_2d_pyvtk.py": "writes files",
    "exm_structured_mesh_vtk.py": "writes files",
    "exvis_beam_soli8.py": "is for vis_vedo",
    "exn_bar2m.py": "draws with Matplotlib itself",
    "exs_beam1.py": "draws with Matplotlib itself",
    "exs_beambar2.py": "draws nothing",
    "exm_stress_2d_2.py": "takes 12 s, and draws as exm_stress_2d.py",
}

EXAMPLES = sorted(path.name for path in examples_dir.glob("ex*.py")
                  if "import calfem.vis_mpl as cfv" in path.read_text(encoding="utf-8")
                  and path.name not in NOT_RUN)


@pytest.mark.parametrize("example", EXAMPLES)
def test_example_with_plotly(example, monkeypatch):
    shown = []
    monkeypatch.setattr(cfv_plotly, "_show_in_browser",
                        lambda figures, *args, **kwargs: shown.extend(figures))
    monkeypatch.delenv("PLOTLY_RENDERER", raising=False)
    monkeypatch.setitem(sys.modules, "calfem.vis_mpl", cfv_plotly)
    monkeypatch.setattr(calfem, "vis_mpl", cfv_plotly)
    monkeypatch.syspath_prepend(str(examples_dir))
    monkeypatch.chdir(examples_dir)
    cfv_plotly.close_all()

    runpy.run_path(example, run_name="__main__")

    assert len(shown) > 0
    for figure in shown:
        assert len(figure.data) > 0
        figure.to_json()
