# -*- coding: utf-8 -*-
"""
Test the functions that display text and tables, in a Jupyter kernel and outside it.
"""

import importlib
import re
import sys
from pathlib import Path

root_dir = Path(__file__).parent.parent
src_dir = root_dir / "src"
sys.path.insert(0, str(src_dir))

import pytest

import calfem.utils as cfu

USE_SRC = "import sys; sys.path.insert(0, %r)" % str(src_dir)


def run_notebook(notebook, folder=root_dir):
    """Run a notebook in a new kernel. An error in a cell gives an error here."""
    pytest.importorskip("ipykernel")
    nbclient = pytest.importorskip("nbclient")
    nbclient.NotebookClient(notebook, timeout=120, kernel_name="python3",
                            resources={"metadata": {"path": str(folder)}}).execute()
    return notebook


def test_display_in_a_notebook():
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.utils as cfu; import numpy as np",
        "cfu.disp('text')",
        "cfu.disp_par('text')",
        "cfu.disp_bold('text')",
        "cfu.disp_bold_par('text')",
        "cfu.disp_h1('text')",
        "cfu.disp_h2('text')",
        "cfu.disp_h3('text')",
        "cfu.disp_array(np.array([[1.0, 2.0]]), ['a', 'b'], fmt='.1f')",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))

    shown = [cell.outputs[0].data for cell in notebook.cells[1:]]
    assert [data["text/html"] for data in shown[:-1]] == [
        "text", "<p>text</p>", "<b>text</b>", "<p><b>text</b></p>",
        "<h1>text</h1>", "<h2>text</h2>", "<h3>text</h3>"]
    assert [data["text/plain"] for data in shown[:-1]] == [
        "text", "text", "**text**", "**text**", "# text", "## text", "### text"]

    table = shown[-1]
    assert table["text/html"].startswith("<table>")
    assert "1.0<" in table["text/html"] and "2.0<" in table["text/html"]
    assert "| 1.0 | 2.0 |" in table["text/plain"]


def test_matrix_and_geometry_in_a_notebook():
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.utils as cfu; import calfem.geometry as cfg",
        "cfu.disp_matrix([[1.0, 0.0], [0.0, 2.0]], bc=[1])",
        "cfg.Geometry()",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))
    matrix, geometry = [cell.outputs[0].data for cell in notebook.cells[1:]]
    assert matrix["text/html"].startswith("<table") and "rgba" in matrix["text/html"]
    assert matrix["text/plain"].split() == ["1", "2", "1", "1", "0", "2", "0", "2"]
    assert geometry == {"text/plain": "Geometry without points"}


def loads_plotly(output):
    """Older versions of Plotly write a script before the first figure."""
    data = output.get("data", {})
    return list(data) == ["text/html"] and "window.PlotlyConfig" in data["text/html"]


def test_plotly_figures_are_shown_once(monkeypatch):
    pytest.importorskip("plotly")
    # Plotly shows figures in another way in a terminal in VS Code
    monkeypatch.delenv("VSCODE_PID", raising=False)
    nbformat = pytest.importorskip("nbformat")
    lines = [
        USE_SRC + "; import calfem.vis_plotly as cfv",
        "cfv.figure(); cfv.draw_matrix([[1.0]])",     # shown by the notebook
        "cfv.show()",
        "cfv.figure(); cfv.draw_matrix([[1.0]])",
        "cfv.title('Changed'); cfv.show()",
        "cfv.figure(); fig = cfv.draw_matrix([[1.0]]); cfv.show()",
        "cfv.show_and_wait()",
    ]
    cells = [nbformat.v4.new_code_cell(line) for line in lines]
    notebook = run_notebook(nbformat.v4.new_notebook(cells=cells))
    figures = [["application/vnd.plotly.v1+json" in output.get("data", {})
                for output in cell.outputs if output.output_type != "stream"
                and not loads_plotly(output)]
               for cell in notebook.cells[1:]]
    assert figures == [[True], [], [True], [True], [True], []]


INSTALL = '%pip install -q "calfem-python[notebook]>=4.0.0.dev0"'


def example_notebook(name):
    """Read a notebook in examples. The installation is removed, since the tests use src."""
    nbformat = pytest.importorskip("nbformat")
    notebook = nbformat.read(root_dir / "examples" / name, as_version=4)
    first = next(cell for cell in notebook.cells if cell.cell_type == "code")
    assert first.source.splitlines()[0] == INSTALL
    first.source = first.source.replace(INSTALL, "")
    return notebook


@pytest.mark.parametrize("name", ["exs_beam1.ipynb", "exs_beam2.ipynb", "exs_beam2_study.ipynb",
                                  "exm_plate_study.ipynb", "exs_bar2_assembly.ipynb",
                                  "exs_spring.ipynb", "exs_flw_temp1.ipynb",
                                  "exs_own_element.ipynb", "exs_flw_ring.ipynb",
                                  "exm_plotly.ipynb", "exs_truss_shape.ipynb",
                                  "exm_bracket.ipynb"])
def test_example_notebooks(name, tmp_path):
    if name.endswith(("_study.ipynb", "_assembly.ipynb")):
        pytest.importorskip("ipywidgets")
    if name in ("exm_plate_study.ipynb", "exs_truss_shape.ipynb", "exm_bracket.ipynb"):
        pytest.importorskip("anywidget")
    if name == "exm_plotly.ipynb":
        pytest.importorskip("plotly")
    nbformat = pytest.importorskip("nbformat")
    notebook = example_notebook(name)
    notebook.cells.insert(0, nbformat.v4.new_code_cell(USE_SRC))
    run_notebook(notebook, tmp_path)

    # Errors in a function that is called by interact are shown in the widget
    widgets = notebook.metadata.get("widgets", {}).get("application/vnd.jupyter.widget-state+json", {})
    errors = [output["evalue"] for widget in widgets.get("state", {}).values()
              for output in widget["state"].get("outputs", []) if output["output_type"] == "error"]
    assert errors == []


def test_finished_element_in_the_notebook():
    """The exercise is solved with the hints in it, and the element is used in the model."""
    notebook = example_notebook("exs_own_element.ipynb")
    element = next(cell for cell in notebook.cells if "def flow_element" in cell.source)
    for hint, code in [("Jacobian", "JT = dNr @ coords; detJ = np.linalg.det(JT)"),
                       ("B, the", "B = np.linalg.inv(JT) @ dNr"),
                       ("add the", "Ke += B.T @ D @ B * t*detJ*w")]:
        lines = [line for line in element.source.splitlines() if "# Write: " in line and hint in line]
        assert len(lines) == 1
        element.source = element.source.replace(lines[0], "        " + code)
    nbformat = pytest.importorskip("nbformat")
    notebook.cells.insert(0, nbformat.v4.new_code_cell(USE_SRC))
    run_notebook(notebook)
    checks, model = [cell for cell in notebook.cells if cell.cell_type == "code"][-2:]
    assert "WRONG" not in checks.outputs[0].text
    assert "50.00" in model.outputs[0].data["text/plain"]


def test_page_with_exercises():
    """The site has the notebooks exs_*.ipynb, which can not use Gmsh."""
    page = (root_dir / "docs/docs/exercises.md").read_text(encoding="utf-8")
    links = re.findall(r"\(https://calfem\.github\.io/calfem-python/lab/index\.html\?path=(.*?)\)", page)
    notebooks = {path.name: path.read_text(encoding="utf-8")
                 for path in (root_dir / "examples").glob("exs_*.ipynb")}
    assert sorted(links) == sorted(notebooks)
    assert not any("calfem.mesh" in text or "gmsh" in text for text in notebooks.values())


def test_mesh_in_the_browser(monkeypatch):
    """Gmsh does not exist for Python in the web browser."""
    monkeypatch.setitem(sys.modules, "gmsh", None)
    monkeypatch.delitem(sys.modules, "calfem.mesh", raising=False)
    monkeypatch.setattr(sys, "platform", "emscripten")
    with pytest.raises(ImportError, match="calfem.structured"):
        importlib.import_module("calfem.mesh")


def test_display_in_a_script(capsys, monkeypatch):
    monkeypatch.setattr(cfu, "type_of_script", lambda: "terminal")
    cfu.disp("text")
    cfu.disp_par("text")
    cfu.disp_h2("text")
    cfu.disp_array([[1.0, 2.0]], ["a", "b"], fmt=".1f", tablefmt="plain")
    assert capsys.readouterr().out == "text\n\ntext\n\n\n## text\n\n  a    b\n1.0  2.0\n"


def shell(module, *bases):
    """An object with the class name and module of a shell in IPython."""
    return type("Shell", bases, {"__module__": module})()


def test_type_of_script(monkeypatch):
    class IPython:
        @staticmethod
        def get_ipython():
            return IPython.shell

    class TerminalInteractiveShell:
        pass

    monkeypatch.setitem(sys.modules, "IPython", IPython)
    for IPython.shell, expected in [
        (None, "terminal"),
        (TerminalInteractiveShell(), "ipython"),
        (shell("IPython.terminal.embed", TerminalInteractiveShell), "ipython"),
        (shell("ipykernel.zmqshell"), "jupyter"),
        (shell("google.colab._shell"), "jupyter"),
        (shell("pyodide_kernel.interpreter"), "jupyter"),
    ]:
        assert cfu.type_of_script() == expected

    monkeypatch.delitem(sys.modules, "IPython")
    assert cfu.type_of_script() == "terminal"
