# -*- coding: utf-8 -*-
"""
Run the code in docs/docs/visualisation.md, and check its table of functions.
"""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
sys.path.insert(0, str(root_dir / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

import calfem.vis_mpl as cfv_mpl

PAGE = (root_dir / "docs/docs/visualisation.md").read_text(encoding="utf-8")
TWO_D, PLOTLY_IMPORT, COLORS, MATRIX, THREE_D = re.findall(r"``` Python\n(.*?)```", PAGE, re.DOTALL)


def test_code_for_2d():
    plt.close("all")
    variables = {}
    exec(TWO_D, variables)
    assert [plt.figure(n).axes[0].get_title() for n in plt.get_fignums()] == ["Mesh",
                                                                              "Temperature"]
    exec(COLORS, variables)
    assert plt.gcf().axes[0].collections[0].get_clim() == (0, 100)
    exec(MATRIX, variables)
    assert plt.gca().get_xlim() == (0.5, 15.5)
    plt.close("all")


def test_code_with_plotly(monkeypatch):
    pytest.importorskip("plotly")
    import calfem.vis_plotly as cfv_plotly

    shown = []
    monkeypatch.setattr(cfv_plotly, "show_and_wait",
                        lambda: shown.extend(cfv_plotly._pending_figures))
    line = "import calfem.vis_mpl as cfv\n"
    assert TWO_D.count(line) == 1
    exec(TWO_D.replace(line, PLOTLY_IMPORT), {})
    assert [figure.layout.title.text for figure in shown] == ["Mesh", "Temperature"]
    cfv_plotly.close_all()


def test_code_for_3d(monkeypatch):
    pytest.importorskip("vedo")
    import calfem.vis_vedo as cfv_vedo

    # tests/test_vis_vedo.py draws the figures. Here only the calls are tested
    shown = []
    monkeypatch.setattr(cfv_vedo, "show_and_wait", lambda: shown.append(True))
    exec(THREE_D, {})
    assert shown == [True]


def test_table_of_functions():
    pytest.importorskip("plotly")
    pytest.importorskip("vedo")
    import calfem.vis_plotly as cfv_plotly
    import calfem.vis_vedo as cfv_vedo

    table = PAGE[PAGE.index("## Functions"):]
    modules = [cfv_mpl, cfv_plotly, cfv_vedo]
    rows = [row.strip("|").split("|") for row in table.splitlines() if row.startswith("| `draw")
            or row.startswith("| `eldraw2")]
    assert len(rows) == 11
    for names, *cells in rows:
        for name in re.findall(r"`(\w+)`", names):
            for module, cell in zip(modules, cells):
                assert hasattr(module, name) == bool(cell.strip()), (module.__name__, name)
