# -*- coding: utf-8 -*-
"""
Run the code in docs/docs/parameter_studies.md, and move the sliders in the page, in
docs/docs/assembly.md and in the notebooks in a Jupyter kernel.
"""

import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
src_dir = root_dir / "src"
sys.path.insert(0, str(src_dir))

import pytest

pytest.importorskip("ipywidgets")
pytest.importorskip("ipykernel")
nbclient = pytest.importorskip("nbclient")
nbformat = pytest.importorskip("nbformat")

USE_SRC = "import sys; sys.path.insert(0, %r)" % str(src_dir)
PAGE = (root_dir / "docs/docs/parameter_studies.md").read_text(encoding="utf-8")
CODE = re.findall(r"``` Python\n(.*?)```", PAGE, re.DOTALL)

# The kernel gets the outputs of a slider between two cells
SHOWN = """
for output in {function}.widget.out.outputs:
    data = output.get("data", {{}})
    print(output["output_type"], [name for name in ("image/png", PLOTLY, "text/html")
                                  if name in data][:1], hash(str(data)))
"""


def outputs_of_slider(cells, function, value):
    """
    Move the first slider for a function. Returns the kinds of output before and after,
    and whether the first output, the figure, has changed.
    """
    # A notebook shows no figures when MPLBACKEND is Agg, as on GitHub
    cells = [USE_SRC + "; PLOTLY = 'application/vnd.plotly.v1+json'",
             "%matplotlib inline"] + cells
    look = SHOWN.format(function=function)
    cells += [look, "%s.widget.children[0].value = %r" % (function, value), look]
    notebook = nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(c) for c in cells])
    nbclient.NotebookClient(notebook, timeout=120, kernel_name="python3").execute()

    before, after = [[line.rsplit(" ", 1) for line in cell.outputs[0].text.splitlines()]
                     for cell in (notebook.cells[-3], notebook.cells[-1])]
    return [kind for kind, _ in before], [kind for kind, _ in after], before[0] != after[0]


@pytest.mark.parametrize("module, kind", [("vis_mpl", "image/png"),
                                          ("vis_plotly", "application/vnd.plotly.v1+json")])
def test_sliders_in_the_page(module, kind, monkeypatch):
    if module == "vis_plotly":
        pytest.importorskip("plotly")
        monkeypatch.setenv("PLOTLY_RENDERER", "plotly_mimetype")
    calculate, sliders, table, slow = CODE
    assert calculate.count("calfem.vis_mpl") == 1
    calculate = calculate.replace("calfem.vis_mpl", "calfem." + module)

    before, after, changed = outputs_of_slider([calculate, sliders], "draw_frame", 15)
    assert before == after == ["display_data ['%s']" % kind]
    assert changed

    # The slider that waits for the mouse
    before, after, changed = outputs_of_slider([calculate, sliders, slow], "draw_frame", 15)
    assert before == after == ["display_data ['%s']" % kind]
    assert changed


def test_slider_in_the_assembly_page():
    page = (root_dir / "docs/docs/assembly.md").read_text(encoding="utf-8")
    code = re.findall(r"``` Python\n(.*?)```", page, re.DOTALL)
    before, after, changed = outputs_of_slider([code[0], code[5]], "show_element", 2)
    assert before == after == ["display_data ['text/html']"]
    assert changed


def test_table_in_the_page(capsys):
    variables = {}
    exec(CODE[0], variables)
    exec(CODE[2], variables)
    moments = variables["moments"]
    assert len(moments) == 5 and min(moments) > 0
    assert "Largest moment (Nm)" in capsys.readouterr().out


@pytest.mark.parametrize("name, function, value, kinds", [
    ("exs_beam2_study.ipynb", "draw_frame", 15, ["image/png", "text/html"]),
    ("exm_plate_study.ipynb", "draw_plate", 50, ["image/png"]),
    ("exs_bar2_assembly.ipynb", "show_element", 3, ["text/html"]),
    ("exs_bar2_assembly.ipynb", "show_mesh", 15, ["image/png"]),
])
def test_sliders_in_the_notebooks(name, function, value, kinds):
    notebook = nbformat.read(root_dir / "examples" / name, as_version=4)
    cells = [cell.source for cell in notebook.cells if cell.cell_type == "code"][1:]    # not the installation
    before, after, changed = outputs_of_slider(cells, function, value)
    assert before == after == ["display_data ['%s']" % kind for kind in kinds]
    assert changed


def test_the_notebook_has_the_calculation_in_the_page():
    notebook = nbformat.read(root_dir / "examples/exs_beam2_study.ipynb", as_version=4)
    function = CODE[0][CODE[0].index("def frame"):].strip()
    assert function in [cell.source for cell in notebook.cells]


def test_stress_concentration():
    """The plate is compared with the formula by Heywood for a plate with finite width."""
    import matplotlib
    matplotlib.use("Agg")
    notebook = nbformat.read(root_dir / "examples/exm_plate_study.ipynb", as_version=4)
    cells = [cell.source for cell in notebook.cells if cell.cell_type == "code"][1:]    # not the installation
    variables = {}
    for cell in cells:
        if cell.startswith(("import numpy", "L = ", "def make_mesh", "def plate")):
            exec(cell, variables)
    for R in [20, 40]:
        ratio = R/variables["B"]
        expected = (2 + (1 - ratio)**3)/(1 - ratio)*variables["sigma0"]
        assert variables["plate"](R)[3].max() == pytest.approx(expected, rel=0.04)
